import time

import numpy as np
from nanover.app import record_from_runner
from nanover.recording.reading import iter_recording_file
from nanover.testing.asserts import assert_true_soon
from nanover.trajectory import FrameData
from nanover.trajectory.keys import PARTICLE_POSITIONS
from nanover.utilities.change_buffers import DictionaryChange

from .common import make_runner

POSITIONS = np.array([[0, 0, 0], [1, 1, 1], [2, 2, 2]], dtype=np.float32)
FRAME_COUNT = 5


def record_frames_and_state(runner, path):
    """
    Record a runner while it publishes a state change and a few frames, giving the recorder time to connect and to
    receive each one.
    """
    with record_from_runner(runner, path) as context:
        def send_and_wait(frame):
            prev = context.message_count
            runner.app_server.frame_publisher.send_frame(frame)
            assert_true_soon(lambda: prev < context.message_count)

        runner.app_server.update_state(DictionaryChange(updates={"test.key": "value"}))

        for i in range(FRAME_COUNT):
            frame = FrameData()
            frame.particle_positions = POSITIONS + i
            send_and_wait(frame)


def read_frames_and_updates(path):
    frames, updates = [], []
    for _, frame, update in iter_recording_file(path):
        if frame is not None:
            frames.append(frame)
        if update is not None:
            updates.append(update)
    return frames, updates


def test_record_from_runner_records_frames_and_state(tmp_path):
    """
    Test that recording a runner writes the frames and state changes it publishes.
    """
    path = tmp_path / "recording.nanover.zip"

    with make_runner() as runner:
        record_frames_and_state(runner, path)

    frames, updates = read_frames_and_updates(path)

    assert frames, "no frames were recorded"
    np.testing.assert_allclose(
        frames[-1].particle_positions, POSITIONS + FRAME_COUNT - 1
    )
    assert any("test.key" in update.updates for update in updates)


def test_record_from_runner_requests_all_particles(tmp_path):
    """
    Test that the recording has every particle's position when the server sends its clients only a subset of them.
    """
    path = tmp_path / "recording.nanover.zip"

    with make_runner() as runner:
        runner.app_server.shared_frame_options.particles_subset = [0]
        record_frames_and_state(runner, path)

    frames, _ = read_frames_and_updates(path)

    assert frames, "no frames were recorded"
    assert PARTICLE_POSITIONS in frames[-1].frame_dict
    np.testing.assert_allclose(
        frames[-1].particle_positions, POSITIONS + FRAME_COUNT - 1
    )
