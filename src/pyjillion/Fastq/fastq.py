
from enum import Enum
from pyjillion.nuc import NucleotideSequence
from pyjillion.region import Region
from pyjillion.qual import QualitySequence
from typing import Any, Callable, Iterator, Protocol, Self, runtime_checkable
from collections.abc import Set, Iterable
from pathlib import Path
import queue
import threading
from pyjillion.utils import open_file, NewLineType
from typing import IO
from .solexa import convertPhredToSolexa, convertFromSolexaToPhred
from collections.abc import Callable
from pyjillion.datastore import DataStore, DataStoreProviderHints

class FastqQualityCodec(Enum):
    offset:int
    toPhredConverter: Callable[[int],int]
    fromPhredConverter : Callable[[int],int]
    
    SANGER = (33, lambda f: f, lambda f:f)
    ILLUMINA = (64, lambda f: f, lambda f:f)
    SOLEXA = (64, convertFromSolexaToPhred, convertPhredToSolexa)

    def __new__(cls, offset, toPhredConverter, fromPhredConverter):
        obj = object.__new__(cls)
        obj.offset = offset
        obj.toPhredConverter = toPhredConverter
        obj.fromPhredConverter = fromPhredConverter
        return obj

    def decode(self, encoded_qualities:str)->QualitySequence:
        return QualitySequence.of([self.toPhredConverter(ord(c) - self.offset) for c in encoded_qualities])
    def encode(self, quals:QualitySequence)->str:
        return "".join([chr(self.fromPhredConverter(q.value)+ self.offset) for q in quals])
class FastqRecord:
    def __init__(self, id, sequence, qualities,comment=None):
        self.id = id
        self.comment = comment
        self.sequence = NucleotideSequence.of(sequence)
        self.qualities = QualitySequence.of(qualities)
        if len(self.qualities) != len(self.sequence):
            raise ValueError("lengths of sequence and qualities do no match")

    def trim(self, region: Region) -> FastqRecord:
        return FastqRecord(self.id, self.sequence.trim(region), self.qualities.trim(region), self.comment)
    def __str__(self):
        return f"FastqRecord(id={self.id}, comment={self.comment}, sequence={self.sequence}, qualities={self.qualities})"
    def __eq__(self, other: object) -> bool:
        if not isinstance(other, FastqRecord):
            return NotImplemented
        return self.id == other.id and self.comment == other.comment and self.sequence == other.sequence and self.qualities==other.qualities
    def __repr__(self):
        return f"FastqRecord(id={self.id}, comment={self.comment}, sequence={self.sequence}, qualities = {self.qualities})"
    def __len__(self):
        return len(self.sequence)
    
class FastqVisitorCallback(Protocol):
    def halt(self):
        ...
    def get_position(self)->int:
        """ Get the byte position of the given parser (uncompressed)"""
        ...
class FastqRecordVisitor(Protocol):
    def visit_seq(self, seq: str):
        ...
    def visit_quals(self, seq: str):
            ...
    def visit_record_end(self):
        ...
    def halted(self):
        ...

class FastqVisitor(Protocol):
    def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment:str|None) ->FastqRecordVisitor | None:
        ...
    def visit_end(self):
        ...
    def halted(self):
        ...

class FastqVisitorAdapter(FastqVisitor):
    def __init__(self, delegate: FastqVisitor):
        self._delegate = delegate

    def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment:str|None) ->FastqRecordVisitor | None:
        return self._delegate.visit_def_line(callback, id, comment)

    def visit_end(self):
        self._delegate.visit_end()

    def halted(self):
        self._delegate.halted()

class FastqParser(Protocol):
    def parse(self, visitor: FastqVisitor):
        ... 
class SimpleCallback(FastqVisitorCallback):
    position:int=0

    def __init__(self):
        self.value = False

    def halt(self):
        self.value = True   
    def get_position(self):
        return self.position
class BasicFastqRecordVisitor(FastqRecordVisitor):
    callback:FastqVisitorCallback
    consumer:Callable[[FastqRecord|Sentinel]]
    filter: Callable[[FastqRecord], bool] |None

    id:str
    comment:str|None
    current_sequence = ""
    current_qualities = ""
    quality_codec:FastqQualityCodec

    def __init__(self, consumer:Callable[[FastqRecord|Sentinel]],  callback: FastqVisitorCallback, id: str, comment: str|None, filter: Callable[[FastqRecord], bool] |None=None, quality_codec:FastqQualityCodec=FastqQualityCodec.SANGER ):
        self.callback = callback
        self.id = id
        self.comment = comment
        self.consumer = consumer
        self.quality_codec = quality_codec
        self.filter = filter

    def visit_seq(self, seq: str):
        self.current_sequence += seq
    def visit_quals(self, seq: str):
        self.current_qualities += seq
    def visit_record_end(self):
        record = FastqRecord(self.id, NucleotideSequence.of(self.current_sequence),  self.quality_codec.decode(self.current_qualities), self.comment,)
        if self.filter:
            if filter(record):
                self.consumer(record)
        else:
            self.consumer(record)
           
    def halted(self):
        self.consumer(STOP)
class FastqFileParser(FastqParser):
    def __init__(self, path: Path):
        self.path = path
    def parse(self, visitor: FastqVisitor):
        with open_file(str(self.path), "rt") as f:
            current_record_visitor = None
            callback = SimpleCallback()
            in_seq=True
            num_seq_lines=0
            line = f.readline()
            while line:
                if callback.value:
                    if current_record_visitor is not None:
                        current_record_visitor.halted()
                    break
                if num_seq_lines==0 and line.startswith("@"):
                    if current_record_visitor is not None:
                        current_record_visitor.visit_record_end()
                        current_record_visitor = None
                    in_seq=True
                    # TODO handle comments?
                    
                    current_record_visitor =visitor.visit_def_line(callback=callback, id=line[1:].strip(), comment=None)
                    
                elif line.startswith("+"):
                    in_seq=False
                elif in_seq:
                    if current_record_visitor is not None:
                        current_record_visitor.visit_seq(seq=line.strip())
                    num_seq_lines+=1
                else:
                    if current_record_visitor is not None:
                        current_record_visitor.visit_quals(seq=line.strip())
                    num_seq_lines-=1
                callback.position = f.tell()
                line = f.readline()

            if current_record_visitor is not None and callback.value is False:
                current_record_visitor.visit_record_end()
                in_seq=True
            if callback.value:
                visitor.halted()
            else:
                visitor.visit_end()


class Sentinel:
    def __repr__(self):
        return "STOP"
STOP = Sentinel()   

class FilteredByIDFastqVisitorAdapter(FastqVisitor):
    delegate:FastqVisitor
    include_ids: Set[str] | None = None, 
    exclude_ids: Set[str] | None = None

    def __init__(self, delegate:FastqVisitor,
                     include_ids: Set[str] | None = None, 
                     exclude_ids: Set[str] | None = None):
        self.delegate = delegate
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
    def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment:str|None) ->FastqRecordVisitor | None:
        if self.include_ids and id not in self.include_ids:
            return None
        if self.exclude_ids and id in self.exclude_ids:
            return None
        return self._delegate.visit_def_line(callback, id, comment)

    def visit_end(self):
        self._delegate.visit_end()

    def halted(self):
        self._delegate.halted()


class FastqRecordGenerator:
    def __init__(self, parser: FastqParser, include_ids: Set[str]| None = None,  exclude_ids: Set[str]| None = None, quality_codec=FastqQualityCodec.SANGER, filter: Callable[[FastqRecord], bool] |None=None):
        self.parser = parser
        self.quality_codec = quality_codec
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
        self.filter = filter
        self.queue = queue.Queue()
        self.thread = threading.Thread(target=self._parse)
        self.thread.start()

    def _parse(self):

        yielding_visitor = YieldingFastqVisitor(self.queue,quality_codec = self.quality_codec, filter=self.filter)
        if self.include_ids or self.exclude_ids:
            visitor = FilteredByIDFastqVisitorAdapter(yielding_visitor, include_ids=self.include_ids, exclude_ids=self.exclude_ids)
        else:
            visitor = yielding_visitor
        self.parser.parse(visitor)

    def __iter__(self) -> Iterator[FastqRecord]:
        while True:
            record = self.queue.get()
            if record is STOP:
                break
            yield record
    

    
        

    

class YieldingFastqVisitor(FastqVisitor, FastqRecordVisitor):

    def __init__(self,queue: queue.Queue, quality_codec=FastqQualityCodec.SANGER, filter: Callable[[FastqRecord], bool] |None=None):
        self.current_record_visitor = None
        self.queue = queue
        self.quality_codec = quality_codec
        self.filter = filter

    def _put(self, record):
        self.queue.put(record)
    def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment: str|None) -> FastqRecordVisitor | None:
        
        return BasicFastqRecordVisitor(consumer= self._put, callback=callback, id=id, comment=comment, quality_codec=self.quality_codec, filter=self.filter )
    
        
    
    def visit_end(self):
        self._put(STOP)

    def halted(self):
        self._put(STOP)


def iterate_fastq_records(path: Path, 
                          include_ids: Set[str]| None = None,
                          
                          exclude_ids: Set[str]| None = None,
                          quality_codec=FastqQualityCodec.SANGER,
                          filter: Callable[[FastqRecord], bool] |None=None,
                          ):
 
    return FastqRecordGenerator(FastqFileParser(path), \
                                include_ids=include_ids, \
                                    exclude_ids=exclude_ids, quality_codec=quality_codec, \
                                        filter=filter)



    
class FastqWriter(Protocol):
    path : str
    is_open: bool
    bases_per_line: int
    new_line: NewLineType
    quality_codec: FastqQualityCodec
    fh: IO[Any]
    def __init__(self, path: str, bases_per_line=200, new_line: NewLineType =NewLineType.UNIX, quality_codec = FastqQualityCodec.SANGER):
        if bases_per_line < 1:
            raise ValueError("bases per line must be positive number")
        if not isinstance(new_line, NewLineType):
            raise ValueError("new_line value must be NewLineType")
        self.path = path
        self.is_open = True
        self.bases_per_line=bases_per_line
        self.new_line = new_line
        self.quality_codec = quality_codec

    def close(self) -> None:
        if self.is_open:
            self.is_open = False
            self.fh.close()

    def __enter__(self):
        self.fh = open_file(f"{self.path}", mode="wt")
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

    def writeAll(self, iter : Iterable[FastqRecord]):
        for r in iter:
            self.write(r)

    def write(self, record : FastqRecord):
        # write all parts into a list and then combine into a single string
        # this should make writing to the file handle threadsafe
        lines = []
        
        if record.comment is not None and record.comment !="":
            lines.append(f"@{record.id} {record.comment}")
        else:
            lines.append(f"@{record.id}")
        

        seq_text = str(record.sequence)
        chunks = [seq_text[i:i + self.bases_per_line] for i in range(0, len(seq_text), self.bases_per_line)]
        for line in chunks:
            lines.append(line)
        lines.append("+")

        qual_text = self.quality_codec.encode(record.qualities)
        for line in [qual_text[i:i + self.bases_per_line] for i in range(0, len(qual_text), self.bases_per_line)]:
            lines.append(line)

        # add extra blank to the list to add the final new line
        lines.append("")
        # write the joined string as a single write operation
        self.fh.write(self.new_line.value.join(lines))

@runtime_checkable
class FastqDataStore(DataStore[FastqRecord], Protocol):
    pass


class CountingFastqVisitor(FastqVisitor):
    count:int=0
    filter: Callable[[FastqRecord], bool] |None=None

    def __init__(self, filter: Callable[[FastqRecord], bool] |None=None):
        self.filter = filter
    def _increment(self):
        self.count +=1

    def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment:str|None) ->FastqRecordVisitor | None:
        if self.filter:
            return BasicFastqRecordVisitor(consumer= self._increment, id=id, comment=comment, callback= callback)
        self._increment()
        return None
    
    def visit_end(self):
        pass

    def halted(self):
        pass

class SingleFastqFinderVisitor(FastqVisitor):
    record:FastqRecord=None
    quality_codec:FastqQualityCodec
    id:str
    filter: Callable[[FastqRecord], bool] |None

    def __init__(self, id:str, quality_codec = FastqQualityCodec.SANGER, filter: Callable[[FastqRecord], bool] |None=None):
        self.id=id
        self.quality_codec =quality_codec
        self.filter = filter
    def _setRecord(self, record:FastqRecord):
        if self.filter:
            if self.filter(record):
                self.record = record
                self.callback.halt()
        else:
            self.record = record
            self.callback.halt()

    def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment:str|None) ->FastqRecordVisitor | None:
        if self.id==id:
            self.callback= callback
            return BasicFastqRecordVisitor(consumer=self._setRecord, id=id, comment=comment, callback=callback, quality_codec=self.quality_codec, filter=self.filter)
        return None
    
    def visit_end(self):
        pass

    def halted(self):
        pass

class LargeFastqDataStore(FastqDataStore):
    path:Path
    quality_codec:FastqQualityCodec
    parser:FastqFileParser

    include_ids: Set[str] | None
    exclude_ids: Set[str] | None
    filter: Callable[[FastqRecord], bool] |None
    is_closed:bool=False

    def __init__(self, path:Path, quality_codec = FastqQualityCodec.SANGER, include_ids: Set[str] | None = None, 
        exclude_ids: Set[str] | None = None, filter: Callable[[FastqRecord], bool] |None=None):
        self.quality_codec =quality_codec
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
        self.quality_codec =quality_codec
        self.filter = filter
        self.parser = FastqFileParser(path)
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
    def __contains__(self, key) ->bool:
        if self.include_ids and id not in self.include_ids:
            return False
        if self.exclude_ids and id in self.exclude_ids:
            return False
        finding_visitor = SingleFastqFinderVisitor(id=key, filter=self.filter)
        if self.include_ids or self.exclude_ids:
            visitor = FilteredByIDFastqVisitorAdapter(finding_visitor, include_ids=self.include_ids, exclude_ids=self.exclude_ids)
        else:
            visitor = finding_visitor

        self.parser.parse(visitor)
        return finding_visitor.record is not  None
    def __len__(self) -> int:
        counting_visitor = CountingFastqVisitor(self.filter)
        if self.include_ids or self.exclude_ids:
            visitor = FilteredByIDFastqVisitorAdapter(counting_visitor, include_ids=self.include_ids, exclude_ids=self.exclude_ids)
        else:
            visitor = counting_visitor

        self.parser.parse(visitor)
        return counting_visitor.count

    def __getitem__(self, id:str) -> FastqRecord:
        if self.include_ids and id not in self.include_ids:
            raise KeyError
        if self.exclude_ids and id in self.exclude_ids:
            raise KeyError
        finding_visitor = SingleFastqFinderVisitor(self.filter)
        if self.include_ids or self.exclude_ids:
            visitor = FilteredByIDFastqVisitorAdapter(finding_visitor, include_ids=self.include_ids, exclude_ids=self.exclude_ids)
        else:
            visitor = finding_visitor

        self.parser.parse(visitor)
        return finding_visitor.record
        
    def __iter__(self) -> Iterator[FastqRecord]:
        return iter(iterate_fastq_records(path=self.path, include_ids=self.include_ids, exclude_ids=self.exclude_ids,  quality_codec=self.quality_codec, filter=self.filter))

class DefaultFastqDataStore(FastqDataStore):
    records : dict[str,FastqRecord]
    is_closed: bool
    def __init__(self, records: dict[str,FastqRecord]):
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
    def __getitem__(self, id:str) -> FastqRecord:
        self._confirmOpen()
        return self.records[id]
    def __contains__(self, key):
        self._confirmOpen()
        return key in self.records
    def __iter__(self) -> Iterator[FastqRecord]:
        for r in self.records.values():
            self._confirmOpen()
            yield r

class PositionVisitor(FastqVisitor):
    current_id:str
    current_pos:int
    def __init__(self, 
                 record_offsets : dict[str,int],include_ids: Set[str] | None = None, 
                 exclude_ids: Set[str] | None = None,
                 filter: Callable[[FastqRecord], bool] |None = None):
        self.record_offsets= record_offsets
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
        self.filter = filter

    def _consumeRecord(self, fastaRecord:FastqRecord|Sentinel):
        if isinstance(fastaRecord,FastqRecord):
            self.record_offsets[self.current_id] = self.current_pos

    def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment:str|None) ->FastqRecordVisitor | None:
        if self.include_ids is not None and id not in self.include_ids:
            return None
        if self.exclude_ids is not None and id in self.exclude_ids:
            return None
        
        
        if self.filter is None:
            self.record_offsets[id] = callback.get_position()
            return None
        self.current_id = id
        self.current_pos= callback.get_position()
        return BasicFastqRecordVisitor(consumer = self._consumeRecord,
                                                   callback=callback,
                                                   id=id, comment=comment,
                                                   filter = self.filter)
   
    def visit_end(self):
       pass
    def halted(self):
        pass
class IndexedFastqDataStore(FastqDataStore):
  
    is_closed: bool
    path:Path
    include_ids: Set[str] | None
    exclude_ids: Set[str] | None
    filter: Callable[[FastqRecord], bool] |None

    def __init__(self, path:Path,
                           include_ids: Set[str] | None = None, exclude_ids: Set[str] | None = None,
                           filter: Callable[[FastqRecord], bool] |None = None):
        self.record_offsets = dict()
        self.path = path
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
        self.is_closed=False
        self.filter =filter
        

        visitor = PositionVisitor(self.record_offsets, include_ids=include_ids, exclude_ids=exclude_ids, filter=filter)
        FastqFileParser(path).parse(visitor)

    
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
    def __getitem__(self, id:str) -> FastqRecord:
        self._confirmOpen()
        offset =  self.record_offsets[id]
        singleVisitor = SingleFastqFinderVisitor()
        FastqFileParser(self.path, seek=offset).parse(singleVisitor)
        return singleVisitor.fastaRecord
    def __iter__(self) -> Iterator[FastqRecord]:
        self._confirmOpen()
        return iter(iterate_fastq_records(self.path, self.include_ids, self.exclude_ids))


def create_fastq_datastore(path:Path, 
                           hints:Set[DataStoreProviderHints] = set(),
                           include_ids: Set[str] | None = None, exclude_ids: Set[str] | None = None,
                           filter: Callable[[FastqRecord], bool] |None = None) -> FastqDataStore:
    
    if DataStoreProviderHints.ITERATION_ONLY in hints:
        return LargeFastqDataStore(path, include_ids=include_ids, exclude_ids= exclude_ids, filter=filter)
    if DataStoreProviderHints.OPTIMIZE_IN_MEMORY in hints:
       return IndexedFastqDataStore(path, include_ids=include_ids, exclude_ids= exclude_ids, filter=filter)
    if filter is None:
        return DefaultFastqDataStore({r.id: r for r in iterate_fastq_records(path, include_ids=include_ids, exclude_ids=exclude_ids)})
    
    return DefaultFastqDataStore({r.id: r for r in iterate_fastq_records(path, include_ids=include_ids, exclude_ids=exclude_ids) if filter(r)})
   
   