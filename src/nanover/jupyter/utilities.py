import dataclasses
import logging
import time
from abc import ABC, abstractmethod
from collections.abc import Iterable, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from functools import partial
from itertools import count
from logging import getLogger
from os import PathLike
from typing import Any, TypedDict

import numpy as np
from ipywidgets import Output

from nanover.app import OmniRunner
from nanover.app.discovery import DiscoveryEndpoint
from nanover.app.record import BackgroundRecordingContext, record_from_runner
from nanover.app.selection import (
    INTERACTION_METHOD_DEFAULT,
    KEY_PROPERTY_HIDE,
    KEY_PROPERTY_INTERACTION_METHOD,
    KEY_PROPERTY_RENDERER,
    KEY_PROPERTY_VELOCITY_RESET,
    KEY_SELECTED_PARTICLE_IDS,
    RENDERER_DEFAULT,
)
from nanover.client.app_client import NanoverImdClient
from nanover.core import AppServerMinimalImd, get_websocket_address_from_hub
from nanover.core.app_server import StateService
from nanover.core.types import CommandHandler
from nanover.essd import DiscoveryClient
from nanover.imd import ParticleInteraction
from nanover.imd.imd_state import interaction_to_dict
from nanover.mdanalysis import frame_data_to_mdanalysis
from nanover.trajectory import FrameData
from nanover.trajectory.frame_dict import MINIMUM_USABLE_FRAME_KEYS
from nanover.utilities.change_buffers import DictionaryChange
from nanover.utilities.transforms import (
    Transform,
    matrix_from_state_transform,
    snap_quaternion_to_y_axis,
)

from .controls import show_app_server_controls, show_runner_controls
from .modes import Mode


@contextmanager
def suppress_and_log_exceptions(logger=None):
    logger = logger or getLogger()
    try:
        yield
    except Exception:
        logger.exception("Suppressed exception:")


class NanoverSharedUtilities(ABC):
    def __init__(self, app_server: AppServerMinimalImd):
        self.app_server = app_server
        self.objects = SceneObjectsUtility(app_server)
        self.panels = PanelsUtility(app_server)
        self.interactions = InteractionsUtility(app_server)
        self.selections = SelectionsUtility(app_server)
        self.transforms = TransformsUtility(app_server)
        self.handles = TransformHandlesUtility(app_server)

    @property
    def simulation_transform(self) -> Transform:
        """Transform from server space to simulation space, include the x-coordinate flip."""
        return self.transforms.fetch_transform("simulation") or Transform.x_axis_flip()

    @simulation_transform.setter
    def simulation_transform(self, value: Transform):
        self.transforms.update_transform("simulation", parent="root", transform=value)

    scene_transform = simulation_transform

    @property
    @abstractmethod
    def current_frame(self) -> FrameData:
        """Current aggregate frame data."""

    @property
    def has_minimum_usable_frame(self):
        """
        True if the current frame contains basic topology and particle positions.
        """
        return MINIMUM_USABLE_FRAME_KEYS < self.current_frame.frame_dict.keys()

    def wait_until_minimum_usable_frame(self, check_interval=0.01, timeout=1):
        """
        Wait until the client has basic topology information and particle
        positions.

        :param check_interval: Interval at which to check if a frame has been
            received.
        :param timeout: Timeout after which to stop waiting for a frame.
        :return: The current :class:`FrameData` containing basic topology and positions.
        :raises Exception: if no frame is received.
        """
        endtime = 0 if timeout is None else time.monotonic() + timeout

        while not self.has_minimum_usable_frame:
            if 0 < endtime < time.monotonic():
                raise TimeoutError("Timed out waiting for basic topology.")
            time.sleep(check_interval)

        return self.current_frame

    @property
    def box_size(self):
        """Simulation box vectors as a vector3 of axis lengths."""
        return np.linalg.norm(self.current_frame.box_vectors, axis=1)

    def copy_shared_state(self):
        """Make a full copy of the current shared state."""
        return self.app_server.copy_state()

    def get_shared_state_value(self, key: str, default=None):
        """Get the current value of a given key in the shared state."""
        with self.app_server.lock_state() as state:
            return state.get(key, default)

    def set_shared_state_value(self, key: str, value):
        """Set the value of a given key in the shared state."""
        self.app_server.update_state(DictionaryChange(updates={key: value}))

    def notify_all(self, message: str | None = None, **kwargs):
        """Send a notification to all clients."""
        if message is not None:
            kwargs["message"] = message

        for command in self.app_server.commands:
            if command.endswith("/notify"):
                self.app_server.run_command(command, kwargs)

    def define_command(
        self, key: str, *, handler: CommandHandler, icon="❓", label="unnamed command"
    ):
        """Define a new command on the server."""
        self.app_server.register_command(key, callback=handler, icon=icon, label=label)

    def remove_command(self, key):
        """Remove a command from the server."""
        self.app_server.unregister_command(key)

    def hide_solvent(self):
        """Create a selection called `solvent` that hides all residues named `HOH`."""
        universe = frame_data_to_mdanalysis(self.current_frame)
        indices = universe.select_atoms("resname HOH").indices
        self.selections.update_selection("solvent", particle_ids=indices, hide=True)

    def show_controls(self):
        """Return a Jupyter display with server controls."""
        show_app_server_controls(self.app_server)

    def make_ghost_from_mdanalysis(self, key: str, *, atoms):
        from nanover.jupyter.ghosts import GhostMoleculeData, GhostMoleculeObject

        return GhostMoleculeObject.from_ghost_data(
            key,
            ghost_data=GhostMoleculeData.from_atom_group(atoms),
            utilities=self,
        )

    def make_ghost_from_frame_data(
        self, key: str, *, frame_data: FrameData, atom_indices: Iterable[int]
    ):
        from nanover.jupyter.ghosts import GhostMoleculeData, GhostMoleculeObject

        ghost_data = GhostMoleculeData.from_frame_data(
            frame_data, atom_indices=atom_indices
        )

        return GhostMoleculeObject.from_ghost_data(
            key,
            ghost_data=ghost_data,
            utilities=self,
        )

    def intersect_transform_handles(self, point) -> dict | None:
        """Return the first transform handle that contains the given point, if any."""
        for key, handle in self.handles.all_prefixed_items():
            object_to_root = self.transforms.fetch_transform_root(handle["parent"])
            local_point = object_to_root.points_parent_to_local(point)
            center, radius = handle["sphere"]
            if np.linalg.norm(np.subtract(local_point, center)) < radius:
                return handle
        return None

    def show_logging(self):
        """Returns a Jupyter Output element that prints out everything logged via python."""
        output = Output()

        class Handler(logging.Handler):
            def emit(self, record: logging.LogRecord):
                with output:
                    print(self.format(record))

        logging.getLogger().addHandler(Handler())
        return output

    def get_first_headset_transform(self, snap_rotation=False):
        def get_first_headset_position_rotation():
            with self.app_server.lock_state() as state:
                avatar = next(
                    (value for key, value in state.items() if key.startswith("avatar."))
                )
            head = next(
                value for value in avatar["components"] if "headset" in value["name"]
            )

            return head["position"], head["rotation"]

        position, rotation = get_first_headset_position_rotation()

        if snap_rotation:
            rotation = snap_quaternion_to_y_axis(rotation)

        transform = Transform.from_state_transform([*position, *rotation])
        return transform


class NanoverClientUtilities(NanoverSharedUtilities):
    @staticmethod
    def list_discovery_web(host: str):
        for item in DiscoveryEndpoint.from_host(host).get_listing():
            info = item["info"]
            print(
                f"{item['code']}: '{info['name']}' @ {info.get('wss', info.get('ws', 'UNKNOWN'))}"
            )

    @staticmethod
    def list_discovery(
        *, address: str | None = None, port: int | None = None, duration=5.0
    ):
        with DiscoveryClient(address, port) as discovery_client:
            for hub in discovery_client.search_for_services(duration):
                address = get_websocket_address_from_hub(hub)
                print(f"'{hub.name}' @ {address}")

    @classmethod
    def from_client(cls, client: NanoverImdClient):
        return cls(client)

    def __init__(self, client: NanoverImdClient):
        super().__init__(client)
        self.client = client

    @property
    def current_frame(self) -> FrameData:
        return self.client.current_frame

    def use_recording_commands(self):
        self.app_server.run_command("use_recording_commands", {})

    def use_transform_handles(self):
        self.app_server.run_command("use_transform_handles", {})

    def dont_send_solvent(self):
        self.app_server.run_command("dont_send_solvent", {})


class NanoverRunnerUtilities(NanoverSharedUtilities):
    _recording_path: str | None = None
    _recording_count = 0
    _recorder: BackgroundRecordingContext | None = None
    _next_checkpoint_index = 0

    @classmethod
    def from_runner(cls, runner: OmniRunner):
        return cls(runner)

    def __init__(self, runner: OmniRunner):
        super().__init__(runner.app_server)
        self.runner = runner
        self.modes = ModesManager(self)
        self.resources = ResourcesManager(self)

    @property
    def current_frame(self) -> FrameData:
        return self.app_server.frame_publisher.current_frame or FrameData()

    def dont_send_solvent(self):
        universe = frame_data_to_mdanalysis(self.current_frame)
        solvent = universe.select_atoms("not resname HOH").indices
        self.runner.app_server.shared_frame_options.particles_subset = solvent

    def show_controls(self):
        show_runner_controls(self.runner)

    def start_recording(self):
        self.stop_recording()

        name = (
            self.runner.simulation.name
            if self.runner.simulation is not None
            else "empty"
        )
        self._recording_path = f"RECORDING-{self._recording_count}-{name}.nanover.zip"
        self._recorder = record_from_runner(self.runner, self._recording_path)
        self._recording_count += 1
        self.notify_all(f"STARTED RECORDING to {self._recording_path}")

    def stop_recording(self):
        if self._recorder is not None:
            self._recorder.close()
            self.notify_all(f"FINISHED RECORDING to {self._recording_path}")

    def mark_checkpoint(self):
        self.runner.app_server.update_state(
            DictionaryChange(updates={"mark.checkpoint": self._next_checkpoint_index})
        )
        self.notify_all(f"MARKED CHECKPOINT {self._next_checkpoint_index}")
        self._next_checkpoint_index += 1

    def use_recording_commands(self):
        self.define_command(
            "user/recording/start",
            handler=self.start_recording,
            icon="⏺️",
            label="start recording",
        )
        self.define_command(
            "user/recording/stop",
            handler=self.stop_recording,
            icon="⏹️",
            label="stop recording",
        )
        self.define_command(
            "user/recording/checkpoint",
            handler=self.mark_checkpoint,
            icon="🚩",
            label="mark checkpoint",
        )

    def add_interaction_mode(self, mode: Mode, name: str, icon="👆"):
        self.modes.add_mode(mode, name, icon)

    def use_transform_handles(self):
        from .transform_handles import use_transform_handles

        use_transform_handles(self)


class ModesManager:
    def __init__(self, utilities: NanoverSharedUtilities):
        self._utilities = utilities
        self._active_mode = Mode()
        self._modes = {"normal": Mode()}

        prev_cursors: dict[str, dict] = {}

        def on_interaction_started(*, key: str, interaction: ParticleInteraction):
            with suppress_and_log_exceptions():
                self._active_mode.on_interaction_started(
                    key=key, interaction=interaction
                )

        def on_interaction_stopped(*, key: str, interaction: ParticleInteraction):
            with suppress_and_log_exceptions():
                self._active_mode.on_interaction_stopped(
                    key=key, interaction=interaction
                )

        def on_interaction_updated(*, key: str, interaction: ParticleInteraction):
            with suppress_and_log_exceptions():
                self._active_mode.on_interaction_updated(
                    key=key, interaction=interaction
                )

        def on_cursor_updated(*, key: str, cursor: dict):
            prev_cursor = prev_cursors.get(key, {})
            prev_cursors[key] = cursor

            with suppress_and_log_exceptions():
                self._active_mode.on_cursor_updated(key=key, cursor=cursor)

            prev_held = set(prev_cursor.get("heldbuttons", []))
            next_held = set(cursor.get("heldbuttons", []))
            pressed = next_held - prev_held
            released = prev_held - next_held

            for button in pressed:
                with suppress_and_log_exceptions():
                    self._active_mode.on_button_pressed(
                        key=key, cursor=cursor, button=button
                    )
            for button in released:
                with suppress_and_log_exceptions():
                    self._active_mode.on_button_released(
                        key=key, cursor=cursor, button=button
                    )

        self._utilities.app_server.imd.interaction_started.add_callback(
            on_interaction_started
        )
        self._utilities.app_server.imd.interaction_stopped.add_callback(
            on_interaction_stopped
        )

        self._utilities.app_server.imd.interaction_updated.add_callback(
            on_interaction_updated
        )

        def on_state_updated(*, access_token: str, change: DictionaryChange):
            for key, value in change.updates.items():
                if key.startswith("cursor"):
                    with suppress_and_log_exceptions():
                        on_cursor_updated(key=key, cursor=value)

        self._utilities.app_server.state_dictionary.content_updated.add_callback(
            on_state_updated
        )

    def enter_mode(self, name="normal", *, notify=True):
        if notify:
            self._utilities.notify_all(f"MODE {name}")

        with suppress_and_log_exceptions():
            self._active_mode.on_exit()

        self._active_mode = self._modes[name]

        with suppress_and_log_exceptions():
            self._active_mode.on_enter()

    def add_normal_mode(self):
        self.add_mode(Mode(), "normal")

    def add_mode(self, mode: Mode, name: str, icon="👆"):
        self._modes[name] = mode
        self._utilities.define_command(
            f"user/mode/{name}",
            handler=lambda: self.enter_mode(name),
            icon=icon,
            label=f"{name} mode",
        )

    def remove_mode(self, name: str):
        mode = self._modes.pop(name, None)

        if mode is not None:
            self._utilities.remove_command(f"user/mode/{name}")

    def clear_all_modes(self):
        for mode in set(self._modes.keys()):
            self.remove_mode(mode)

        self._modes.clear()
        self._modes["normal"] = Mode()
        self.enter_mode()


@dataclass(kw_only=True)
class ResourceRecord:
    key: str
    type: str
    path: PathLike[str] | str


class ResourcesManager:
    def __init__(self, utilities: NanoverSharedUtilities):
        self._utilities = utilities
        self._resources: dict[str, ResourceRecord] = {}

        # xr client knows to use this command to retrieve image data
        utilities.define_command("resources/fetch", handler=self.fetch_resource)

    def fetch_resource(self, key: str):
        asset = self._resources.get(key, None)

        if asset is None:
            return {}

        with open(asset.path, "rb") as file:
            return {"data": file.read()}

    def update_resource(self, key: str, *, type: str, path: str):
        self._resources[key] = ResourceRecord(key=key, type=type, path=path)
        self._refresh()

    def remove_resource(self, key: str):
        self._resources.pop(key, None)
        self._refresh()

    def _refresh(self):
        index = {
            key: dataclasses.asdict(resource)
            for key, resource in self._resources.items()
        }
        self._utilities.set_shared_state_value("resources.index", index)


class StateKeysUtility:
    prefix = ""

    @classmethod
    def from_runner(cls, runner: OmniRunner):
        return cls(runner.app_server)

    @classmethod
    def from_client(cls, client: NanoverImdClient):
        return cls(client)

    @classmethod
    def from_app_server(cls, app_server: StateService):
        return cls(app_server)

    def __init__(self, state: StateService):
        self._state = state
        self._buffer = DictionaryChange()
        self._keys: set[str] = set()
        self._depth = 0

    def __enter__(self):
        self._depth += 1
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self._depth -= 1
        self.check_flush()

    def update_object(self, key: str, value: dict[str, Any]):
        self._buffer.updates[key] = value
        self.check_flush()

    def remove_object(self, key: str):
        self._buffer.updates.pop(key, None)
        self._buffer.removals = {key, *self._buffer.removals}
        self.check_flush()

    def all_prefixed(self):
        with self._state.lock_state() as state:
            return {
                key.removeprefix(self.prefix)
                for key in state
                if key.startswith(self.prefix)
            }

    def all_prefixed_items(self):
        with self._state.lock_state() as state:
            return {
                key.removeprefix(self.prefix): value
                for key, value in state.items()
                if key.startswith(self.prefix)
            }.items()

    def check_flush(self):
        if self._depth == 0:
            self.flush()

    def flush(self):
        self._keys |= self._buffer.updates.keys()
        self._state.update_state(self._buffer)
        self._buffer = DictionaryChange()

    def clear(self):
        """Clear all keys modified by this instance."""
        self._buffer = DictionaryChange(removals=self._keys)
        self._keys = set()
        self.check_flush()

    def clear_all(self):
        """Clear all keys of this type."""
        self._buffer = DictionaryChange(
            removals={f"{self.prefix}{key}" for key in self.all_prefixed()}
        )
        self._keys = set()
        self.check_flush()


class SelectionsUtility(StateKeysUtility):
    prefix = "selection."

    def update_selection(
        self,
        key: str,
        *,
        particle_ids: list[int] | None = None,
        renderer=RENDERER_DEFAULT,
        interaction_method=INTERACTION_METHOD_DEFAULT,
        velocity_reset=False,
        hide=False,
    ):
        self.update_object(
            f"{self.prefix}{key}",
            {
                "id": f"{self.prefix}{key}",
                "selected": {
                    KEY_SELECTED_PARTICLE_IDS: particle_ids
                    if particle_ids is not None
                    else [],
                },
                "properties": {
                    KEY_PROPERTY_RENDERER: renderer,
                    KEY_PROPERTY_INTERACTION_METHOD: interaction_method,
                    KEY_PROPERTY_VELOCITY_RESET: velocity_reset,
                    KEY_PROPERTY_HIDE: hide,
                },
            },
        )

    def modify_selection(
        self,
        key: str,
        *,
        particle_ids: list[int] | None = None,
        renderer: dict | str | None = None,
        interaction_method: str | None = None,
        velocity_reset: bool | None = False,
        hide: bool | None = None,
    ):
        with self._state.lock_state() as state:
            selection: dict[str, Any] = {**state[f"{self.prefix}{key}"]}

        if particle_ids is not None:
            selection["selected"] = particle_ids

        if renderer is not None:
            selection["properties"][KEY_PROPERTY_RENDERER] = renderer

        if interaction_method is not None:
            selection["properties"][KEY_PROPERTY_INTERACTION_METHOD] = (
                interaction_method
            )

        if velocity_reset is not None:
            selection["properties"][KEY_PROPERTY_VELOCITY_RESET] = velocity_reset

        if hide is not None:
            selection["properties"][KEY_PROPERTY_HIDE] = hide

        self.update_object(f"{self.prefix}{key}", selection)

    def remove_selection(self, key: str):
        self.remove_object(f"{self.prefix}{key}")


class PanelsUtility(StateKeysUtility):
    prefix = "panel."

    @staticmethod
    def header(
        label="header",
    ):
        return {
            "type": "header",
            "label": label,
        }

    @staticmethod
    def button(
        label="button",
        command="test/hello",
        arguments=None,
    ):
        if arguments is None:
            arguments = {}
        return {
            "type": "button",
            "label": label,
            "command": command,
            "arguments": arguments,
        }

    @staticmethod
    def slider(
        label="slider",
        variable="variable.dummy",
        range=(0.0, 1.0),
        integer=False,
        step=None,
    ):
        return {
            "type": "slider",
            "label": label,
            "variable": variable,
            "range": range,
            "integer": integer,
            "step": step,
        }

    def update_panel(
        self,
        key: str,
        *elements: Any,
        position=(0.0, 0.0, 0.0),
        label="Unnamed panel",
        **kwargs,
    ):
        self.update_object(
            f"{self.prefix}{key}",
            {
                "position": position,
                "label": label,
                "elements": elements,
                **kwargs,
            },
        )

    def remove_panel(self, key: str):
        self.remove_object(f"{self.prefix}{key}")


class InteractionsUtility(StateKeysUtility):
    prefix = "interaction."

    def update_interaction(self, key: str, interaction: ParticleInteraction):
        self.update_object(f"{self.prefix}{key}", interaction_to_dict(interaction))

    def remove_interaction(self, key: str):
        self.remove_object(f"{self.prefix}{key}")


class StateTransformEntry(TypedDict):
    transform: Sequence[float]
    parent: str | None


class TransformsUtility(StateKeysUtility):
    prefix = "transform."

    def update_transform(
        self,
        key: str,
        *,
        transform: Transform,
        parent="simulation",
    ):
        self.update_object(
            f"{self.prefix}{key}",
            {
                "transform": transform.to_state_transform(),
                "parent": parent,
            },
        )

    def remove_transform(
        self,
        key: str,
    ):
        self.remove_object(f"{self.prefix}{key}")

    def get_parent(self, key: str, *, default=None):
        entry = self.fetch_transform_entry(key)
        return default if entry is None else entry.get("parent", default)

    def fetch_transform_entry(self, key: str) -> StateTransformEntry | None:
        with self._state.lock_state() as state:
            return state.get(f"{self.prefix}{key}", None)

    def fetch_transform(self, key: str, *, default: Transform | None = None):
        entry = self.fetch_transform_entry(key)
        return (
            Transform.from_state_transform(entry["transform"])
            if entry is not None
            else default
        )

    def fetch_transform_root(self, key: str | None):
        matrix = np.identity(4)

        with self._state.lock_state() as state:
            while key is not None:
                entry: StateTransformEntry | None = state.get(
                    f"{self.prefix}{key}", None
                )

                if entry is None:
                    break

                matrix = matrix_from_state_transform(entry["transform"]) @ matrix
                key = entry["parent"]

        return Transform.from_local_to_parent_matrix(matrix)

    def compute_transform_in_other(self, child: str, parent: str):
        """Compute the transform that maps one transform to be a child of another."""
        child_t = self.fetch_transform_root(child)
        parent_t = self.fetch_transform_root(parent)

        return Transform.from_local_to_parent_matrix(
            parent_t.parent_to_local_matrix @ child_t.local_to_parent_matrix
        )

    def reparent_point(self, prev_parent: str, next_parent: str, point):
        """Given a point relative to one parent transform, return it relative to another."""
        return self.compute_transform_in_other(
            prev_parent, next_parent
        ).point_local_to_parent(point)


class TransformHandlesUtility(StateKeysUtility):
    prefix = "handle."

    def update_handle(
        self,
        key: str,
        *,
        parent: str,
        sphere=((0, 0, 0), 0.25),
        translate=True,
        rotate=True,
        scale=False,
        **kwargs,
    ):
        self.update_object(
            f"{self.prefix}{key}",
            dict(
                parent=parent,
                sphere=sphere,
                translate=translate,
                rotate=rotate,
                scale=scale,
                **kwargs,
            ),
        )

    def remove_handle(self, key: str):
        self.remove_object(f"{self.prefix}{key}")


class SceneObjectsUtility(StateKeysUtility):
    prefix = "object."

    def update_shape(
        self,
        key: str,
        *,
        shape="sphere",
        position=(0.0, 0.0, 0.0),
        color=(1.0, 1.0, 1.0, 1.0),
        size=0.1,
        parent="simulation",
        **kwargs,
    ):
        self.update_object(
            f"object.shape.{key}",
            {
                "shape": shape,
                "position": position,
                "color": color,
                "size": size,
                "parent": parent,
                **kwargs,
            },
        )

    def update_line(
        self,
        key: str,
        *,
        positions=((0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
        colors=None,
        color=(1.0, 1.0, 1.0, 1.0),
        size=0.05,
        parent="simulation",
        **kwargs,
    ):
        self.update_object(
            f"object.line.{key}",
            {
                "positions": positions,
                "colors": colors,
                "color": color,
                "size": size,
                "parent": parent,
                **kwargs,
            },
        )

    def update_label(
        self,
        key: str,
        *,
        text="label",
        position=(0.0, 0.0, 0.0),
        color=(1.0, 1.0, 1.0, 1.0),
        size=0.05,
        parent="simulation",
        **kwargs,
    ):
        self.update_object(
            f"object.label.{key}",
            {
                "text": text,
                "position": position,
                "color": color,
                "size": size,
                "parent": parent,
                **kwargs,
            },
        )

    def update_sprite(
        self,
        key: str,
        *,
        texture: str,
        position=(0.0, 0.0, 0.0),
        color=(1.0, 1.0, 1.0, 1.0),
        size=1.0,
        parent="simulation",
        **kwargs,
    ):
        self.update_object(
            f"object.sprite.{key}",
            dict(
                texture=texture,
                position=position,
                color=color,
                size=size,
                parent=parent,
                **kwargs,
            ),
        )

    def remove_shape(self, key: str):
        self.remove_object(f"object.shape.{key}")

    def remove_line(self, key: str):
        self.remove_object(f"object.line.{key}")

    def remove_label(self, key: str):
        self.remove_object(f"object.label.{key}")

    def remove_sprite(self, key: str):
        self.remove_object(f"object.sprite.{key}")


def make_id_generator(prefix=""):
    return partial(next, (f"{prefix}{i}" for i in count()))
