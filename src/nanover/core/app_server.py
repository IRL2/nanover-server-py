from concurrent.futures import Future
from contextlib import AbstractContextManager
from typing import Any, Protocol

from nanover.essd import DiscoveryServer, ServiceHub
from nanover.imd import ImdStateWrapper
from nanover.trajectory import FramePublisher
from nanover.utilities.change_buffers import DictionaryChange
from nanover.utilities.state_dictionary import StateDictionary

from .types import CommandHandler, CommandRegistration


class Closeable(Protocol):
    def close(self) -> None: ...


class StateService(Closeable, Protocol):
    def lock_state(self) -> AbstractContextManager[dict[str, Any]]: ...

    def copy_state(self) -> dict[str, Any]: ...

    def update_state(self, change: DictionaryChange) -> None: ...

    def clear_locks(self) -> None: ...

    @property
    def state_dictionary(self) -> StateDictionary: ...


class CommandService(Protocol):
    @property
    def commands(self) -> dict[str, CommandRegistration]: ...

    def run_command(self, name: str, arguments: dict[str, Any]) -> Future: ...

    def register_command(
        self,
        name: str,
        callback: CommandHandler,
        *,
        label: str | None = None,
        icon: str | None = None,
        default_arguments: dict | None = None,
        owner: Any = None,
    ) -> None: ...

    def unregister_command(self, name: str, owner: Any = None) -> None: ...

    def unregister_all(self, owner: Any) -> None: ...


class ImdService(Closeable, Protocol):
    @property
    def frame_publisher(self) -> FramePublisher: ...

    @property
    def imd(self) -> ImdStateWrapper: ...


class DiscoveryService(Closeable, Protocol):
    @property
    def discovery(self) -> DiscoveryServer | None: ...

    def add_service(self, name: str, port: int) -> None: ...

    @property
    def service_hub(self) -> ServiceHub: ...


class AppServerMinimal(CommandService, StateService, Protocol): ...


class AppServerMinimalImd(CommandService, StateService, ImdService, Protocol): ...


class AppServer(CommandService, StateService, ImdService, DiscoveryService, Protocol):
    @property
    def name(self) -> str: ...


def basic_info_string(app_server: AppServer):
    protocols = ", ".join(
        f"{protocol}://localhost:{port}"
        for protocol, port in app_server.service_hub.services.items()
    )

    discovery = app_server.discovery

    return f'Serving "{app_server.name}" ({protocols}), ' + (
        f"discoverable on all interfaces on port {discovery.port}"
        if discovery
        else "without discovery"
    )


def get_websocket_address_from_app_server(app_server: AppServer):
    """
    Retrieve the advertised address for connecting to a server over insecure websocket (ws) protocol.
    """
    return get_websocket_address_from_hub(app_server.service_hub, host="localhost")


def get_websocket_address_from_hub(hub: ServiceHub, *, host: str | None = None):
    parts = hub.get_service_address("ws")
    assert parts is not None
    host_, port = parts
    address = f"ws://{host or host_}:{port}"
    return address


MAX_MESSAGE_SIZE = 128 * 1024 * 1024
