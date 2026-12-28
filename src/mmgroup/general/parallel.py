r"""Control of the number of processes used in module ``mmgroup.general``

Some functions in ``mmgroup.general`` can distribute independent
sub-tasks over several processes, using python's standard module
``multiprocessing``. By default, only one process is used. Then the
module ``multiprocessing`` is not even imported.

The number of processes used by default is set with function
``set_n_processes``. Functions that support parallel execution also
have a keyword argument ``n_processes``; if that argument is ``None``
(the default) then the global setting is used.

If ``multiprocessing`` is unavailable or cannot start processes on the
operating system in use, then the functions silently fall back to
serial execution.

On operating systems that start new processes by *spawning* (e.g.
Windows and macOS), a script using several processes must protect its
top-level code with ``if __name__ == "__main__":``.
"""

import os
import numpy as np

_N_PROCESSES = 1        # global default
_mp = None              # module ``multiprocessing``, imported on demand
_attached = []          # shared memory blocks attached in a worker process


def set_n_processes(n):
    r"""Set the default number of processes used in ``mmgroup.general``

    Here ``n`` is a positive integer. If ``n`` is ``0`` or ``None``
    then the number of CPUs of the computer is used. The default is
    ``1``, which means that no additional process is ever started.
    The function returns the previous setting.
    """
    global _N_PROCESSES
    old = _N_PROCESSES
    if n is None or n == 0:
        n = os.cpu_count() or 1
    n = int(n)
    if n < 1:
        raise ValueError("Number of processes must be positive")
    _N_PROCESSES = n
    return old


def get_n_processes():
    r"""Return the default number of processes used in ``mmgroup.general``"""
    return _N_PROCESSES


def resolve_n_processes(n = None):
    r"""Return the number of processes to be used

    Here ``n`` is the value of a keyword argument ``n_processes`` of
    a function. ``None`` means the global default, and ``0`` means the
    number of CPUs.
    """
    if n is None:
        return _N_PROCESSES
    if n == 0:
        return os.cpu_count() or 1
    n = int(n)
    if n < 1:
        raise ValueError("Number of processes must be positive")
    return n


def _multiprocessing():
    r"""Import ``multiprocessing`` (at most once); ``None`` on failure"""
    global _mp
    if _mp is None:
        try:
            import multiprocessing
            _mp = multiprocessing
        except ImportError:
            _mp = False
    return _mp or None


def attach_array(descriptor):
    r"""Attach a numpy array stored in shared memory (in a worker)

    Here ``descriptor`` is as returned by ``Workers.share``. The array
    shares its memory with the process that created it. It is
    writable, since the C code of ``Orbit_Lin2`` rejects read-only
    arrays; but it must not be modified.
    """
    from multiprocessing import shared_memory
    name, shape, dtype = descriptor
    try:
        shm = shared_memory.SharedMemory(name = name, track = False)
    except TypeError:
        # Python < 3.13: the block must not be tracked (and deleted)
        # by this process, so we undo the registration
        shm = shared_memory.SharedMemory(name = name)
        try:
            from multiprocessing import resource_tracker
            resource_tracker.unregister(shm._name, "shared_memory")
        except Exception:
            pass
    _attached.append(shm)          # keep the memory mapped
    return np.ndarray(shape, dtype = np.dtype(dtype), buffer = shm.buf)


class Workers:
    r"""Context manager providing a pool of worker processes

    ``with Workers(n) as w:`` yields an object ``w``. If ``n > 1`` and
    a pool can be started then ``w.pool`` is a
    ``multiprocessing.Pool`` object with ``n`` processes; otherwise
    ``w.pool`` is ``None`` and the caller must work serially. The
    pool is terminated, and all shared memory blocks created with
    method ``share`` are released, when the context is left.
    """
    def __init__(self, n_processes):
        self.n = n_processes
        self.pool = None
        self._shared = []

    def __enter__(self):
        if self.n > 1:
            mp = _multiprocessing()
            if mp is not None:
                try:
                    self.pool = mp.get_context().Pool(self.n)
                except (ImportError, OSError, NotImplementedError,
                        PermissionError):
                    self.pool = None
        return self

    def share(self, array):
        r"""Copy a numpy array into shared memory

        Returns a descriptor that a worker process can pass to
        function ``attach_array``, or ``None`` if shared memory is
        not available; then the caller has to send the array to the
        workers in the ordinary way.
        """
        try:
            from multiprocessing import shared_memory
            shm = shared_memory.SharedMemory(create = True,
                size = max(1, array.nbytes))
        except (ImportError, OSError, NotImplementedError, ValueError):
            return None
        self._shared.append(shm)
        # On Linux, shared memory lives in a file system (/dev/shm) that
        # may be small, e.g. in a docker container or if several test
        # processes run in parallel. Writing beyond its capacity kills
        # the process with a bus error. So we reserve the space first;
        # that raises OSError if there is not enough space.
        fd = getattr(shm, "_fd", None)
        if fd is not None and hasattr(os, "posix_fallocate"):
            try:
                os.posix_fallocate(fd, 0, shm.size)
            except OSError:
                self._release(shm)
                return None
        view = np.ndarray(array.shape, dtype = array.dtype,
            buffer = shm.buf)
        view[:] = array
        del view
        return (shm.name, tuple(array.shape), array.dtype.str)

    def _release(self, shm):
        r"""Release a shared memory block created by this object"""
        if shm in self._shared:
            self._shared.remove(shm)
        try:
            shm.close()
            shm.unlink()
        except (OSError, BufferError, FileNotFoundError):
            pass

    def __exit__(self, *args):
        if self.pool is not None:
            self.pool.terminate()
            self.pool.join()
            self.pool = None
        for shm in list(self._shared):
            self._release(shm)
        self._shared = []
        return False
