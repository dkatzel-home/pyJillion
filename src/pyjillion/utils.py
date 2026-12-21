import gzip
from enum import Enum
from collections.abc import Iterable
from pathlib import Path
from typing import Any, IO, Self

def open_file(path: str|Path, mode: str = "rt")->IO[Any]:
    """
    Open a local file, transparently decompressing .gz and .gzip files.

    Args:
        path (str): The local path to the file.
        mode (str): The mode passed to the file opener.

    Returns:
        file object: A file-like object that can be used to read the contents of the file.
    """
       
    if str(path).lower().endswith((".gz", ".gzip")):
        return gzip.open(path, mode=mode)
    return open(path, mode=mode)

class NewLineType(Enum):
    UNIX = "\n"
    WINDOWS = "\r\n"
    MAC_9 ="\r"

def is_iterable_instance(obj) -> bool:
    """Checks if the passed in object is Iterable by checking
    either if it is an instance of Iterable or has the legacy __getitem__ method"""
    return isinstance(obj, Iterable) or hasattr(obj, "__getitem__")
