import os
import multiprocessing


def get_threads() -> int:
    if hasattr(os, "sched_getaffinity"):
        try:
            return len(os.sched_getaffinity(0))
        except Exception:
            pass
    return int(multiprocessing.cpu_count())


def get_physical_threads(max_threads: int) -> int:
    """
    Return the number of unique physical CPU cores available in the current
    affinity mask (e.g. SLURM cgroup), capped at `max_threads`. Avoids
    SMT/hyperthreading oversubscription during AVX-512 / oneDNN PyTorch CPU
    inference.
    """
    if hasattr(os, "sched_getaffinity"):
        try:
            cores: set[tuple[str, str]] = set()
            for cpu_id in os.sched_getaffinity(0):
                base = f"/sys/devices/system/cpu/cpu{cpu_id}/topology"
                with (
                    open(f"{base}/physical_package_id") as fp,
                    open(f"{base}/core_id") as fc,
                ):
                    cores.add((fp.read().strip(), fc.read().strip()))
            if cores:
                return max(1, min(max_threads, len(cores)))
        except Exception:
            pass
    try:
        import psutil

        physical = psutil.cpu_count(logical=False)
        if physical:
            return max(1, min(max_threads, int(physical)))
    except Exception:
        pass
    return max(1, max_threads)
