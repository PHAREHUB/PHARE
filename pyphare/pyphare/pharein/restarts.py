import contextlib
import os
from pathlib import Path

import numpy as np

from pyphare.core import phare_utilities


def format_time(time):
    """
    0.006 == "00000.00600"
    """
    return f"{time:0>11.5f}"


def dump(simulator, time, time_step):
    new_restart_made = simulator.cpp_sim.dump_restarts(time, time_step)
    if new_restart_made:
        try_delete_obsolete_restarts(simulator, time)


def try_delete_obsolete_restarts(simulator, present_time):
    restart_options = simulator.simulation.restart_options

    if "keep_last" not in restart_options:
        return  # nothing to do

    directory = restart_dir(restart_options)
    saved_times = saved_restart_times(directory)
    times_until_now = [time for time in saved_times if not_later(time, present_time)]

    if len(times_until_now) < len(saved_times):
        warn_of_later_restarts(directory, latest_time=saved_times[-1])

    nbr_obsolete = max(0, len(times_until_now) - restart_options["keep_last"])
    for obsolete_time in times_until_now[:nbr_obsolete]:
        remove_restart(directory, obsolete_time)


def saved_restart_times(directory):
    """ascending; directories whose name is not a time are ignored"""
    times = []
    for path_object in Path(directory).iterdir():
        if path_object.is_dir():
            with contextlib.suppress(ValueError):
                times.append(float(path_object.name))
    return sorted(times)


def not_later(saved_time, present_time):
    """saved_time comes from a directory name, rounded to 5 decimals: the restart just written
    may look later than it is. No relative tolerance: at large times it would reach the next name"""
    largest_name_rounding, drift_of_summed_steps = 5e-6, 1e-9
    return saved_time <= present_time + largest_name_rounding + drift_of_summed_steps


def remove_restart(directory, time):
    import shutil

    try:
        shutil.rmtree(str(Path(directory) / format_time(time)))
    except OSError as e:
        import warnings

        warnings.warn(f"Failed to remove restart directory {time}: {e}")


def warn_of_later_restarts(directory, latest_time):
    """called at each restart written, normally shown once: python skips an identical warning"""
    import warnings

    from pyphare import cpp

    if cpp.mpi_rank() == 0:
        warnings.warn(
            f"{directory} has restarts later than the present time of this run, up to "
            f"{format_time(latest_time)}: they belong to another run. 'keep_last' ignores them "
            "until this run passes their time, and restart_time='auto' would start from the latest"
        )


def restart_dir(restart_options):
    return restart_options.get("dir", "phare_outputs")


def restart_time(restart_options):
    if "restart_time" in restart_options:
        if restart_options["restart_time"] == "auto":
            return find_latest_time_from_restarts(restart_options)
        return restart_options["restart_time"]
    return None


def restored_time(restart_options):
    restart_options = restart_options or {}
    label = restart_options.get("restart_time")
    if label is None:
        return 0

    from pyphare import cpp

    etc = cpp.cpp_etc_lib()
    folder = etc.restart_path_for_time(restart_dir(restart_options), label)
    if not Path(folder).is_dir():
        return label
    return etc.restored_time(folder)


def find_latest_time_from_restarts(restart_options):
    directory = restart_dir(restart_options)
    if not Path(directory).is_dir():
        return None

    times = saved_restart_times(directory)
    return times[-1] if times else None


# ------------------------------------------------------------------------------


def validate(sim):
    restart_options = sim.restart_options

    if "elapsed_timestamps" in restart_options:
        import datetime

        restart_options["elapsed_timestamps"] = [
            int(ts.total_seconds()) if isinstance(ts, datetime.timedelta) else ts
            for ts in phare_utilities.np_array_ify(
                restart_options["elapsed_timestamps"]
            )
        ]

        if not np.all(np.diff(restart_options["elapsed_timestamps"]) >= 0):
            raise RuntimeError(
                "Error: restart_options elapsed_timestamps not in ascending order)"
            )

    if "timestamps" in restart_options:
        init_time = sim.start_time()
        final_time = sim.time_stepper.final_time
        timestamps = phare_utilities.snap_to(
            phare_utilities.np_array_ify(restart_options["timestamps"]),
            init_time,
            final_time,
        )
        if sim.is_from_restart():
            timestamps = timestamps[timestamps != init_time]
        restart_options["timestamps"] = timestamps

        if np.any(timestamps < init_time):
            raise RuntimeError(
                f"Error: timestamp({timestamps[timestamps < init_time]}) "
                f"cannot be less than simulation.init_time({init_time}))"
            )
        if np.any(timestamps > final_time):
            raise RuntimeError(
                f"Error: timestamp({timestamps[timestamps > final_time]}) "
                f"cannot be greater than simulation.final_time({final_time}))"
            )
        if not np.all(np.diff(timestamps) >= 0):
            raise RuntimeError(
                "Error: restart_options timestamps not in ascending order)"
            )
        if sim.time_stepper.mode == "constant" and not phare_utilities.on_step_grid(
            timestamps, init_time, sim.time_stepper.time_step
        ):
            raise RuntimeError(
                "Error: restart_options timestamps is inconsistent with simulation.time_step"
                f" (steps of {sim.time_stepper.time_step} from start time {init_time})"
            )

        sim.restart_options["timestamps"] = conserve_existing(sim)


# ------------------------------------------------------------------------------


def conserve_existing(sim):
    """
    trim timestamps from array if files exist for that time and mode is "conserve"
    """

    restart_options = sim.restart_options
    timestamps = restart_options["timestamps"]

    if "mode" in restart_options and restart_options["mode"] == "conserve":
        from pyphare.cpp import cpp_etc_lib

        torm = []

        for i, time in enumerate(timestamps):
            restart_file = cpp_etc_lib().restart_path_for_time(
                sim.restart_file_path(), time
            )

            if os.path.exists(restart_file):
                torm += [i]

        for i in reversed(torm):
            timestamps = np.delete(timestamps, i)

    return timestamps


# ------------------------------------------------------------------------------


def is_restartable_compared_to(curr_sim, prev_sim):
    import operator

    failed = []

    def _do(op, keys):
        for key in keys:
            curr = getattr(curr_sim, key)
            prev = getattr(prev_sim, key)
            if np.any([op(curr, prev)]):
                failed.append((key, curr, prev, op))

    # use negative operator for printing
    _do(operator.ne, ["cells", "dl", "max_nbr_levels"])

    if failed:
        print("ERROR: Simulation not restartable - variable mismatch")
        for key, curr, prev, op in failed:
            print(f"{key} current({curr}) {op.__name__} previous({prev})")

    return not failed
