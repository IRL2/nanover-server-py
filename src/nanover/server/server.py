import concurrent.futures
import dataclasses
import errno
from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
from dataclasses import dataclass
from logging import getLogger
from socket import socket
from ssl import SSLContext
from typing import Protocol, Self

import msgpack
import numpy as np
from websockets.sync.server import Server, ServerConnection, serve

from nanover.core import MAX_MESSAGE_SIZE, AppServer
from nanover.core.commands import CommandMessageHandler
from nanover.server.landing import make_landing_page_server
from nanover.trajectory import FrameData
from nanover.utilities.change_buffers import (
    DictionaryChange,
    ObjectFrozenError,
)
from nanover.utilities.cli import CancellationToken
from nanover.utilities.packing import fallback_encoder


class ServerLike(Protocol):
    socket: socket

    def shutdown(self): ...


class WebSocketServer:
    @classmethod
    def basic_server(
        cls,
        app_server: AppServer,
        *,
        port: int = 0,
        ssl: SSLContext | None = None,
        insecure=True,
    ) -> Self:
        """
        Create a server for the given AppServer, listening for connection over one or both of insecure (ws) and
        secure (wss) websockets.
        """
        server = cls(app_server)

        if ssl is not None:
            server.serve(port=port, service="wss", ssl=ssl)
            server.serve_landing_page(service="https", ssl=ssl)
            port = 0  # choose random port from now on
        if insecure:
            server.serve(port=port, service="ws")

        return server

    def __init__(self, app_server: AppServer):
        self.app_server = app_server
        self.default_frame_options = ClientFrameOptions()
        self._cancellation = CancellationToken()
        self._threads = ThreadPoolExecutor(thread_name_prefix="WebSocketServer")
        self._servers: list[ServerLike] = []

    def close(self) -> None:
        """
        Close all open connections, subscriptions, and stop listening for new connections.
        """
        self._cancellation.cancel()

        for server in self._servers:
            server.shutdown()

        self._threads.shutdown()

    def serve(
        self,
        *,
        host="0.0.0.0",
        port=0,
        ssl: SSLContext | None = None,
        service: str | None = None,
    ) -> Server:
        """
        Listen for websocket connections on the given host and port, using SSL if a context is provided, and registering
        under discovery if a service name is provided.
        """
        try:
            server = serve(
                self._handle_client, host, port, ssl=ssl, max_size=MAX_MESSAGE_SIZE
            )
        except OSError as e:
            if e.errno == errno.EADDRINUSE:
                raise OSError(f"Port {port} already in use.") from None
            raise

        self._servers.append(server)
        self._threads.submit(server.serve_forever)
        if service:
            self.app_server.add_service(service, _get_server_port(server))
        return server

    def serve_landing_page(
        self,
        *,
        host="0.0.0.0",
        port=0,
        ssl: SSLContext | None = None,
        service: str | None = None,
    ):
        try:
            server = make_landing_page_server(host=host, port=port, ssl=ssl)
        except OSError as e:
            if e.errno == errno.EADDRINUSE:
                raise OSError(f"Port {port} already in use.") from None
            raise

        self._servers.append(server)
        self._threads.submit(server.serve_forever)
        if service:
            self.app_server.add_service(service, _get_server_port(server))

    def _handle_client(self, websocket: ServerConnection) -> None:
        _WebSocketClientHandler(
            self.app_server,
            websocket,
            self._cancellation,
            self.default_frame_options,
        ).listen()

    def __enter__(self) -> Self:
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()


@dataclass(kw_only=True)
class ClientFrameOptions:
    particles_subset: Iterable[int] | None = None
    discard_velocities: bool = False
    discard_forces: bool = False

    def apply(self, frame: FrameData):
        if self.discard_forces:
            del frame.particle_forces
            del frame.particle_forces_system
        if self.discard_velocities:
            del frame.particle_velocities
        if self.particles_subset is not None:
            frame.particle_subset = np.asarray(self.particles_subset, dtype=np.uint32)
            frame.particle_positions_subset = frame.particle_positions[
                frame.particle_subset
            ]
            del frame.particle_positions


class _WebSocketClientHandler:
    """
    Handles the connection of a single client to the server, subscribing to the server's app server and passing on
    state and frame updates, as well as handling incoming state updates and command requests.
    """

    def __init__(
        self,
        app_server: AppServer,
        websocket: ServerConnection,
        cancellation: CancellationToken,
        default_frame_options: ClientFrameOptions,
    ):
        self.app_server = app_server
        self.websocket = websocket

        self.cancellation = CancellationToken()
        self.cancellation.subscribe_cancellation(self.websocket.close)
        cancellation.subscribe_cancellation(self.close)

        self.user_id: str | None = None

        self.frame_options = default_frame_options

        def send_command(message):
            self.websocket.send(msgpack.packb({"command": message}))

        self._command_handler = CommandMessageHandler(
            send_command, command_service=app_server
        )

        self._logger = getLogger("client handler")
        self._threads = ThreadPoolExecutor(thread_name_prefix="WebSocketClientHandler")

    def close(self):
        self.cancellation.cancel()
        self._threads.shutdown()

    @property
    def frame_publisher(self):
        return self.app_server.frame_publisher

    @property
    def state_dictionary(self):
        return self.app_server.state_dictionary

    def send_frame(self, frame: FrameData):
        self.frame_options.apply(frame)
        self.send_message({"frame": frame.pack_to_dict()})

    def send_state_update(self, change: DictionaryChange):
        self.send_message({"state": change.to_dict()})

    def send_message(self, message):
        self.websocket.send(msgpack.packb(message, default=fallback_encoder))

    def recv_message(self, message: dict):
        def handle_state_update(update):
            change = DictionaryChange.from_dict(update)
            if self.user_id is None:
                self.user_id = _find_user_id(change)
            self.state_dictionary.update_state(None, change)

        def handle_frame_update(frame: dict):
            frame = FrameData.unpack_from_dict(frame)
            if frame.frame_index == 0:
                self.frame_publisher.send_clear()
            self.frame_publisher.send_frame(frame)

        def handle_control_update(control: dict):
            self.frame_options = dataclasses.replace(self.frame_options)
            self.frame_options.particles_subset = control.get(
                "frame.particles_subset", self.frame_options.particles_subset
            )
            self.frame_options.discard_velocities = control.get(
                "frame.discard_velocities", self.frame_options.discard_velocities
            )
            self.frame_options.discard_forces = control.get(
                "frame.discard_forces", self.frame_options.discard_forces
            )

        if "state" in message:
            handle_state_update(message["state"])
        if "command" in message:
            self._command_handler.handle_message(message["command"])
        if "frame" in message:
            handle_frame_update(message["frame"])
        if "control" in message:
            handle_control_update(message["control"])

    def listen(self, frame_interval=1 / 30, state_interval=1 / 30):
        # TODO: error handling!!
        def send_frames():
            for frame in self.frame_publisher.subscribe_latest_frames(
                frame_interval=frame_interval,
                cancellation=self.cancellation,
            ):
                self.send_frame(frame)

        def send_updates():
            with self.state_dictionary.get_change_buffer() as change_buffer:
                self.cancellation.subscribe_cancellation(change_buffer.freeze)
                for change in change_buffer.subscribe_changes(interval=state_interval):
                    self.send_state_update(change)

        def recv_all():
            for data in self.websocket:
                self.recv_message(msgpack.unpackb(data))

            self.cancellation.cancel()

        concurrent.futures.wait(
            [
                self._threads.submit(send_frames),
                self._threads.submit(send_updates),
                self._threads.submit(recv_all),
            ]
        )
        self._threads.shutdown(wait=True)

        # remove keys owned by this user id
        if self.user_id is not None:
            removals = _find_user_owned_keys(self.app_server, self.user_id)
            with suppress(ObjectFrozenError):
                self.state_dictionary.update_state(
                    None, DictionaryChange(removals=removals)
                )

        # remove remote commands
        self._command_handler.unregister_all()


def _find_user_id(change: DictionaryChange):
    avatars = {key for key in change.updates if key.startswith("avatar.")}
    if avatars:
        return avatars.pop().replace("avatar.", "")
    return None


def _find_user_owned_keys(app_server: AppServer, user_id: str):
    """
    Return a set of state keys that are annotated as owned by the given user id.
    """
    keys = set()

    # user id as suffix
    with app_server.state_dictionary.lock_content() as state:
        keys |= {key for key in state if f".{user_id}" in key}

    # user id in interaction owner
    keys |= {
        key
        for key, interaction in app_server.imd.active_interactions.items()
        if interaction.properties.get("owner.id", None) == user_id
    }

    return keys


def _get_server_port(server: ServerLike) -> int:
    """
    Returns the concrete port used by a given websocket server.
    """
    return server.socket.getsockname()[1]
