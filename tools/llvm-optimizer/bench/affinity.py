"""Optional CPU affinity for portable benchmark launchers."""

import ctypes
import os


def windows_affinity():
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    mask_type = ctypes.c_size_t
    kernel.GetCurrentProcess.restype = ctypes.c_void_p
    kernel.GetProcessAffinityMask.argtypes = (ctypes.c_void_p, ctypes.POINTER(mask_type), ctypes.POINTER(mask_type))
    kernel.SetProcessAffinityMask.argtypes = (ctypes.c_void_p, mask_type)
    process = kernel.GetCurrentProcess()
    allowed = mask_type()
    system = mask_type()
    if not kernel.GetProcessAffinityMask(process, ctypes.byref(allowed), ctypes.byref(system)):
        raise ctypes.WinError(ctypes.get_last_error())
    return kernel, process, allowed.value


def available_cpus():
    if hasattr(os, "sched_getaffinity"):
        return os.sched_getaffinity(0)
    if os.name == "nt":
        _, _, mask = windows_affinity()
        return {i for i in range(mask.bit_length()) if mask & (1 << i)}
    return set()


def pin_cpu(cpu):
    if cpu not in available_cpus():
        raise ValueError("the requested CPU is outside the affinity mask, or CPU pinning is unavailable on this host")
    if hasattr(os, "sched_setaffinity"):
        os.sched_setaffinity(0, {cpu})
    else:
        kernel, process, _ = windows_affinity()
        if not kernel.SetProcessAffinityMask(process, 1 << cpu):
            raise ctypes.WinError(ctypes.get_last_error())
