
from collections.abc import Callable
from pyjillion.nuc import NucleotideSequence
from pyjillion.region import Region
from typing import Any, Callable, Iterator, Protocol, IO, Self, runtime_checkable
from collections.abc import Set, Iterable
from pathlib import Path
import queue
import threading
from pyjillion.utils import open_file, NewLineType
from typing import IO
from pyjillion.datastore import DataStore, DataStoreProviderHints

class FastaRecord:
    def __init__(self, id, sequence, comment=None):
        self.id = id
        self.comment = comment
        self.sequence = sequence

    def trim(self, region: Region) -> FastaRecord:
        return FastaRecord(self.id, self.sequence.trim(region), self.comment)
    def __str__(self):
        return f"FastaRecord(id={self.id}, comment={self.comment}, sequence={self.sequence})"
    def __eq__(self, other: object) -> bool:
        if not isinstance(other, FastaRecord):
            return NotImplemented
        return self.id == other.id and self.comment == other.comment and self.sequence == other.sequence
    def __repr__(self):
        return f"FastaRecord(id={self.id}, comment={self.comment}, sequence={self.sequence})"
    def __len__(self):
        return len(self.sequence)
class FastaVisitorCallback(Protocol):
    def halt(self):
        ...
    def get_position(self)->int:
        """ Get the byte position of the given parser (uncompressed)"""
        ...
class FastaRecordVisitor(Protocol):
    def visit_body(self, seq: str):
        ...
    def visit_record_end(self):
        ...
    def halted(self):
        ...

class FastaVisitor(Protocol):
    def visit_def_line(self, callback: FastaVisitorCallback, id: str, comment:str|None) ->FastaRecordVisitor | None:
        ...
    def visit_end(self):
        ...
    def halted(self):
        ...

class FastaVisitorAdapter(FastaVisitor):
    def __init__(self, delegate: FastaVisitor):
        self._delegate = delegate

    def visit_def_line(self, callback: FastaVisitorCallback, id: str, comment:str|None) ->FastaRecordVisitor | None:
        return self._delegate.visit_def_line(callback, id, comment)

    def visit_end(self):
        self._delegate.visit_end()

    def halted(self):
        self._delegate.halted()

class FastaParser(Protocol):
    def parse(self, visitor: FastaVisitor):
        ... 
class SimpleCallback(FastaVisitorCallback):
    position:int=0
    def __init__(self):
        self.value = False
    def halt(self):
        self.value = True   
    def get_position(self):
        return self.position
    
class FastaFileParser(FastaParser):

    def __init__(self, path: Path, seek:int=0):
        self.path = path
        self.seek=seek

    def parse(self, visitor: FastaVisitor):
        with open_file(str(self.path), mode="rt") as f:
            if self.seek >0:
                f.seek(self.seek)
            current_record_visitor = None
            callback = SimpleCallback()
            
            
            line = f.readline()
            while line:
                if callback.value:
                    if current_record_visitor is not None:
                        current_record_visitor.halted()
                    break
                if line.startswith(">"):
                    if current_record_visitor is not None:
                        current_record_visitor.visit_record_end()
                        current_record_visitor = None
                    id_and_comment = line[1:].strip().split(" ", 1)
                    id = id_and_comment[0]
                    comment = id_and_comment[1] if len(id_and_comment) > 1 else None
                    current_record_visitor =visitor.visit_def_line(callback=callback, id=id, comment=comment)
                    
                    
                elif current_record_visitor is not None:
                    current_record_visitor.visit_body(seq=line.strip())
                callback.position = f.tell()
                line = f.readline()
                
            if current_record_visitor is not None and callback.value is False:
                current_record_visitor.visit_record_end()
            if callback.value:
                visitor.halted()
            else:
                visitor.visit_end()


class Sentinel:
    def __repr__(self):
        return "STOP"
STOP = Sentinel()   


class FastaRecordGenerator:
    def __init__(self, parser: FastaParser, include_ids: Set[str]| None = None,  exclude_ids: Set[str]| None = None):
        self.parser = parser
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
        self.queue = queue.Queue()
        self.thread = threading.Thread(target=self._parse)
        self.thread.start()

    def _parse(self):
        yielding_visitor = YieldingFastaVisitor(self.queue)
        class AdapterVisitor(FastaVisitor):
        
            def __init__(self, include_ids: Set[str]| None, exclude_ids: Set[str]| None, delegate: FastaVisitor):
                self.include_ids = include_ids
                self.exclude_ids = exclude_ids
                self._delegate = delegate
                pass

            def visit_def_line(self, callback: FastaVisitorCallback, id: str, comment:str|None) ->FastaRecordVisitor | None:
                if(self.include_ids is not None and id not in self.include_ids):
                    return None
                if(self.exclude_ids is not None and id in self.exclude_ids):
                    return None
                return self._delegate.visit_def_line(callback, id, comment)

            def visit_end(self):
                self._delegate.visit_end()

            def halted(self):
                self._delegate.halted()
        
        visitor = AdapterVisitor(self.include_ids, self.exclude_ids, yielding_visitor)
        self.parser.parse(visitor)

    def __iter__(self) -> Iterator[FastaRecord]:
        while True:
            record = self.queue.get()
            if record is STOP:
                break
            yield record
    

    
class BasicFastaRecordVisitor(FastaRecordVisitor):
    callback:FastaVisitorCallback
    consumer:Callable[[FastaRecord|Sentinel]]
    filter: Callable[[FastaRecord], bool] |None = None
    id:str
    comment:str|None
    current_sequence = ""

    def __init__(self, consumer:Callable[[FastaRecord|Sentinel]], callback: FastaVisitorCallback, id: str, comment: str|None, filter: Callable[[FastaRecord], bool] |None = None):
        self.callback = callback
        self.id = id
        self.comment = comment
        self.consumer = consumer
        self.filter = filter

    def visit_body(self, seq: str):
        self.current_sequence += seq

    def visit_record_end(self):
        record = FastaRecord(self.id, self.current_sequence, self.comment)
        if self.filter:
            if self.filter(record):
                self.consumer(record)
        else:
            self.consumer(record)
    def halted(self):
        self.consumer(STOP)

class SingleRecordFastaVisitor(FastaVisitor):
    fastaRecord:FastaRecord
    first_time=True
    def _setRecord(self, fastaRecord:FastaRecord| Sentinel):
        if isinstance(fastaRecord, FastaRecord):
            self.fastaRecord = fastaRecord
    
    def visit_def_line(self, callback: FastaVisitorCallback, id: str, comment: str|None) -> FastaRecordVisitor | None:
            if not self.first_time:
                
                callback.halt()
                return None
            self.first_time = False
            return BasicFastaRecordVisitor(consumer = self._setRecord,
                                           callback=callback,
                                           id=id, comment=comment)
    def halted(self):
        pass
    def visit_end(self):
        pass
class YieldingFastaVisitor(FastaVisitor):

    def __init__(self,queue: queue.Queue):
        self.current_record_visitor = None
        self.queue = queue
    def _put(self, record):
        self.queue.put(record)

    def visit_def_line(self, callback: FastaVisitorCallback, id: str, comment: str|None) -> FastaRecordVisitor | None:
        
      
        return BasicFastaRecordVisitor(consumer= self._put,
                                       id=id,
                                       comment=comment,
                                       callback = callback
                                       )
        
    
    def visit_end(self):
        self._put(STOP)

    def halted(self):
        self._put(STOP)
    


def iterate_fasta_records(path: Path, 
                          include_ids: Set[str]| None = None,
                          
                          exclude_ids: Set[str]| None = None,
                          ):
 
    return FastaRecordGenerator(FastaFileParser(path), \
                                include_ids=include_ids, \
                                    exclude_ids=exclude_ids)


class FastaIndexVisitorWriter(FastaVisitor):
    current_name:str
    current_pos:int
    current_length:int
    line_length:int|None
    line_bases:int
    first_seq_line:bool
    callback = FastaVisitorCallback
    fh: IO[Any]
    def __init__(self, fh):
        self.fh = fh
        
    def visit_def_line(self, callback, id, comment):
        self.current_name = id
        self.current_length =0
        self.first_seq_line=True
        self.callback = callback
        self.line_bases=0
        self.line_length=None
        return self
    def visit_body(self, seq: str):
        if self.first_seq_line:
            self.current_pos=self.callback.get_position()
            self.line_bases = len(seq)
            self.first_seq_line=False
        elif self.line_length is None:
            # we can compute the number of characters for new lines
            self.line_length = self.callback.get_position() - self.current_pos

        self.current_length+=len(seq)

    def visit_record_end(self):
        if self.line_length is None:
             # we can compute the number of characters for new lines
            self.line_length = self.callback.get_position() - self.current_pos
            
        cols = [self.current_name, 
                str(self.current_length),
                str(self.current_pos), 
                str(self.line_bases), 
                str(self.line_length) ]
        line = "\t".join(cols)
        self.fh.write(line + "\n")

    def visit_end(self):
        pass
    def halted(self):
        pass

    
class FastaWriter():
    path : Path
    is_open: bool
    bases_per_line: int
    new_line: NewLineType
    fh: IO[Any]
    create_index:bool
    def __init__(self, path: str|Path, bases_per_line=80, new_line: NewLineType =NewLineType.UNIX, create_index=False):
        if bases_per_line < 1:
            raise ValueError("bases per line must be positive number")
        if not isinstance(new_line, NewLineType):
            raise ValueError("new_line value must be NewLineType")
        if isinstance(path, str):
            self.path = Path(path)
        else:
            self.path = path
        self.is_open = True
        self.bases_per_line=bases_per_line
        self.new_line = new_line
        self.create_index = create_index
       

    def close(self) -> None:
        if self.is_open:
            self.is_open = False
            self.fh.close()
            if self.create_index:
                self._write_index()
    def _write_index(self):

        with open(f"{self.path}.fai", "wt") as f:
            indexWriter = FastaIndexVisitorWriter(f)
            FastaFileParser(self.path).parse(indexWriter)

    def __enter__(self):
        self.fh = open_file(path=self.path, mode="wt")
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

    def writeAll(self, iter : Iterable[FastaRecord]):
        for r in iter:
            self.write(r)

    def write(self, record : FastaRecord):
        # write all parts into a list and then combine into a single string
        # this should make writing to the file handle threadsafe
        lines = []
        
        if record.comment is not None and record.comment !="":
            lines.append(f">{record.id} {record.comment}")
        else:
            lines.append(f">{record.id}")

        seq_text = str(record.sequence)
        chunks = [seq_text[i:i + self.bases_per_line] for i in range(0, len(seq_text), self.bases_per_line)]
        for line in chunks:
            lines.append(line)

        # add extra blank to the list to add the final new line
        lines.append("")
        self.fh.write(self.new_line.value.join(lines))

@runtime_checkable
class FastaDataStore(DataStore[FastaRecord], Protocol):
    pass


class FilteredByIDVisitorAdapter(FastaVisitor):
    delegate:FastaVisitor
    include_ids: Set[str] | None = None, 
    exclude_ids: Set[str] | None = None

    def __init__(self, delegate:FastaVisitor,
                     include_ids: Set[str] | None = None, 
                     exclude_ids: Set[str] | None = None):
        self.delegate = delegate
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
    def visit_def_line(self, callback: FastaVisitorCallback, id: str, comment:str|None) ->FastaRecordVisitor | None:
        if self.include_ids is not None and id not in self.include_ids:
            return None
        if self.exclude_ids is not None and id in self.exclude_ids:
            return None
        return self.delegate.visit_def_line(callback, id, comment)
    def visit_end(self):
        self.delegate.visit_end()
    def halted(self):
        self.delegate.halted()

class PositionVisitor(FastaVisitor):
    current_id:str
    current_pos:int
    def __init__(self, 
                 record_offsets : dict[str,int],include_ids: Set[str] | None = None, 
                 exclude_ids: Set[str] | None = None,
                 filter: Callable[[FastaRecord], bool] |None = None):
        self.record_offsets= record_offsets
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
        self.filter = filter

    def _consumeRecord(self, fastaRecord:FastaRecord|Sentinel):
        if isinstance(fastaRecord,FastaRecord):
            self.record_offsets[self.id] = self.current_pos

    def visit_def_line(self, callback: FastaVisitorCallback, id: str, comment:str|None) ->FastaRecordVisitor | None:
        if self.include_ids is not None and id not in self.include_ids:
            return None
        if self.exclude_ids is not None and id in self.exclude_ids:
            return None
        
        
        if self.filter is None:
            self.record_offsets[id] = callback.get_position()
            return None
        self.id = id
        self.current_pos= callback.get_position()
        return BasicFastaRecordVisitor(consumer = self._consumeRecord,
                                                   callback=callback,
                                                   id=id, comment=comment,
                                                   filter = self.filter)
   
    def visit_end(self):
       ...
    def halted(self):
        ...
class IndexedFastaDataStore(FastaDataStore):
    record_offsets : dict[str,int]
    is_closed: bool
    path:Path
    include_ids: Set[str] | None
    exclude_ids: Set[str] | None
    filter: Callable[[FastaRecord], bool] |None

    def __init__(self, path:Path,
                           include_ids: Set[str] | None = None, exclude_ids: Set[str] | None = None,
                           filter: Callable[[FastaRecord], bool] |None = None):
        self.record_offsets = {}
        self.path = path
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
        self.is_closed=False
        self.filter =filter
        

        visitor = PositionVisitor(self.record_offsets, include_ids=include_ids, exclude_ids=exclude_ids, filter=filter)
        FastaFileParser(path).parse(visitor)

    
    def close(self):
        self.is_closed = True
    def _confirmOpen(self):
        if self.is_closed:
            raise ValueError("DataStore is Closed")
    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False
    def __enter__(self)-> Self:
        self._confirmOpen()
        return self
    def __len__(self) -> int:
        self._confirmOpen()
        return len(self.record_offsets)
    def __contains__(self, key):
        self._confirmOpen()
        return key in self.record_offsets 
    def __getitem__(self, id:str) -> FastaRecord:
        self._confirmOpen()
        offset =  self.record_offsets[id]
        singleVisitor = SingleRecordFastaVisitor()
        FastaFileParser(self.path, seek=offset).parse(singleVisitor)
        return singleVisitor.fastaRecord
    def __iter__(self) -> Iterator[FastaRecord]:
        self._confirmOpen()
        return iter(iterate_fasta_records(self.path, self.include_ids, self.exclude_ids))

class DefaultFastaDataStore(FastaDataStore):
    records : dict[str,FastaRecord]
    is_closed: bool
    def __init__(self, records: dict[str,FastaRecord]):
        self.records = records
        self.is_closed = False
    def close(self):
        self.is_closed = True
    def _confirmOpen(self):
        if self.is_closed:
            raise ValueError("DataStore is Closed")
    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False
    def __enter__(self)-> Self:
        self._confirmOpen()
        return self
    def __len__(self) -> int:
        self._confirmOpen()
        return len(self.records)
    def __getitem__(self, id:str) -> FastaRecord:
        self._confirmOpen()
        return self.records[id]
    def __contains__(self, key):
        self._confirmOpen()
        return key in self.records
    def __iter__(self) -> Iterator[FastaRecord]:
        for r in self.records.values():
            self._confirmOpen()
            yield r

def create_fasta_datastore(path:Path, 
                           hints:Set[DataStoreProviderHints] = set(),
                           include_ids: Set[str] | None = None, exclude_ids: Set[str] | None = None,
                           filter: Callable[[FastaRecord], bool] |None = None) -> FastaDataStore:

    if DataStoreProviderHints.OPTIMIZE_IN_MEMORY in hints:
        return IndexedFastaDataStore(path, include_ids=include_ids, exclude_ids= exclude_ids, filter=filter)
    if filter is None:
        return DefaultFastaDataStore({r.id: r for r in iterate_fasta_records(path, include_ids=include_ids, exclude_ids=exclude_ids)})
    
    return DefaultFastaDataStore({r.id: r for r in iterate_fasta_records(path, include_ids=include_ids, exclude_ids=exclude_ids) if filter(r)})
   