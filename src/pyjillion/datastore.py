from typing import Self,Any, Callable, Iterator, Protocol,runtime_checkable
from types import TracebackType
from enum import Enum, auto

@runtime_checkable
class DataStore[T](Protocol):
    def __enter__(self)-> Self:
        ...
    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: TracebackType | None,
    ) -> bool | None: ...

    def __contains__(self, key) ->bool:
        ...
    def __len__(self) -> int:
        ...

    def __getitem__(self, id:str) -> T:
        ...
    def __iter__(self) -> Iterator[T]:
        ...

class DataStoreProviderHints(Enum):
    RANDOM_ACCESS=auto(),
    OPTIMIZE_IN_MEMORY = auto(),
    ITERATION_ONLY = auto(),
