"""Compare a path stat with an open descriptor for the same regular file."""

import os


def file_signature(value):
    # On Windows stat(path) can expose creation time as ctime, while
    # fstat(fd) exposes change time. Both agree on birth time on Python 3.12+.
    # Each caller independently checks its before/after ctimes as well.
    timestamp = (getattr(value, "st_birthtime_ns", None) if os.name == "nt"
                 else value.st_ctime_ns)
    return (value.st_dev, value.st_ino, value.st_size, value.st_mtime_ns, timestamp)
