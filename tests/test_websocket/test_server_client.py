import pytest
from hypothesis import given, strategies as st, settings
from nanover.testing import (
    assert_equal_soon,
    assert_in_soon,
    assert_not_in_soon,
)
from nanover.testing.servers import (
    connect_client_to_server,
    make_connected_server_client_setup,
)
from nanover.testing.strategies import (
    command_arguments,
    frames,
    state_updates,
    user_ids,
)
from nanover.testing.utilities import simplify_numpy
from nanover.trajectory import keys
from nanover.utilities.change_buffers import DictionaryChange
from nanover.client import NanoverImdClient


def echo(**arguments):
    return arguments


@pytest.fixture(scope="module")
def reusable_setup():
    with make_connected_server_client_setup() as setup:
        setup.app.register_command("test/identity", echo)
        yield setup


@pytest.fixture(scope="module")
def reusable_setup_two_clients():
    with make_connected_server_client_setup() as setup:
        setup.client.register_command("test/client_echo", echo)
        with connect_client_to_server(setup.server) as client:
            yield setup, client


@settings(max_examples=20)
@given(frame=frames())
def test_websocket_sends_frame(reusable_setup, frame):
    reusable_setup.server_publish_frame(frame)
    reusable_setup.assert_frames_synced_soon()


@settings(max_examples=20)
@given(frame=frames())
def test_websocket_sends_frame_two_clients(reusable_setup_two_clients, frame):
    reusable_setup, client2 = reusable_setup_two_clients

    reusable_setup.server_publish_frame(frame)
    reusable_setup.assert_frames_synced_soon()

    assert_equal_soon(
        lambda: simplify_numpy(reusable_setup.client.current_frame.frame_dict),
        lambda: simplify_numpy(client2.current_frame.frame_dict),
    )

    reusable_setup.server_publish_frame_reset()
    reusable_setup.assert_frames_synced_soon()

    assert_equal_soon(
        lambda: simplify_numpy(reusable_setup.client.current_frame.frame_dict),
        lambda: simplify_numpy(client2.current_frame.frame_dict),
    )


@given(updates=state_updates())
def test_websocket_sends_state(reusable_setup, updates):
    """
    Test that state updates made directly on the server are accurately reflected on the client.
    """
    change = DictionaryChange(updates=updates)
    reusable_setup.server_update_state(change)

    assert_equal_soon(
        lambda: pick(reusable_setup.server_current_state, updates),
        lambda: updates,
    )

    reusable_setup.assert_states_synced_soon()


@given(arguments=command_arguments())
def test_echo_command(reusable_setup, arguments):
    """
    Test that preprepared identity command successfully returns unaltered and arbitrary arguments the command
    is called with.
    """
    result = reusable_setup.client.run_command("test/identity", arguments).result()
    assert result == arguments


@given(arguments=command_arguments())
def test_websocket_register_command(reusable_setup_two_clients, arguments):
    """
    Test one client can call a function registered by another.
    """
    _, extra_client = reusable_setup_two_clients

    assert (
        extra_client.run_command_blocking("test/client_echo", **arguments) == arguments
    )


def test_cleanup_commands():
    name = "test/command_to_remove"
    with make_connected_server_client_setup() as setup:
        with make_connected_server_client_setup() as setup:
            setup.client.register_command(name, echo)
            assert_in_soon(lambda: name, lambda: setup.app.commands)
        assert_not_in_soon(lambda: name, lambda: setup.app.commands)


@settings(max_examples=20)
@given(frame=frames())
def test_client_frame_reset(reusable_setup, frame):
    reusable_setup.server_publish_frame(frame)
    reusable_setup.assert_frames_synced_soon()

    reusable_setup.server_publish_frame_reset()
    reusable_setup.assert_frames_synced_soon()


@given(
    user_id=user_ids(),
    fields=st.sets(
        st.text(
            min_size=1,
            max_size=16,
            alphabet=st.characters(codec="utf-8", exclude_characters="."),
        ),
        min_size=1,
        max_size=4,
    ),
)
def test_disconnect_cleans_owned_keys(reusable_setup, user_id, fields):
    """
    Test that client disconnecting causes server to clear keys "owned" by that client.
    """
    updates = {f"{field}.{user_id}": True for field in fields}
    updates[f"avatar.{user_id}"] = True  # field used to establish user_id

    first = next(iter(updates))

    with NanoverImdClient.from_app_server(reusable_setup.app) as client:
        client.update_state(DictionaryChange(updates=updates))

        assert_in_soon(lambda: first, lambda: reusable_setup.server_current_state)
        assert all(key in reusable_setup.server_current_state for key in updates)

    assert_not_in_soon(lambda: first, lambda: reusable_setup.server_current_state)
    assert all(key not in reusable_setup.server_current_state for key in updates)


@settings(max_examples=20)
@given(frame=frames())
def test_client_frame(reusable_setup, frame):
    """
    Test that state updates made directly on the server are accurately reflected on the client.
    """
    reusable_setup.client.publish_frame(frame, frame_index=0)

    def simplify(frame):
        return simplify_numpy(
            drop(
                frame.frame_dict,
                {keys.SIMULATION_COUNTER, keys.SERVER_TIMESTAMP},
            )
        )

    assert_equal_soon(
        lambda: simplify(reusable_setup.client.current_frame),
        lambda: simplify(frame),
    )


def pick(dictionary, keys):
    return {key: value for key, value in dictionary.items() if key in keys}


def drop(dictionary, keys):
    return {key: value for key, value in dictionary.items() if key not in keys}
