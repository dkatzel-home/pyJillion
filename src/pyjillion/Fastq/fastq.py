
from enum import Enum
from pyjillion.nuc import NucleotideSequence
from pyjillion.region import Region
from pyjillion.qual import QualitySequence
from typing import Any, Callable, Iterator, Protocol, TypeAlias
from collections.abc import Generator, Set, Iterable
from pathlib import Path
import queue
import threading
from pyjillion.utils import open_file, NewLineType
from typing import IO
from .solexa import convertPhredToSolexa, convertFromSolexaToPhred
from collections.abc import Callable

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
    def __init__(self):
        self.value = False

    def halt(self):
        self.value = True   
class FastqFileParser(FastqParser):
    def __init__(self, path: Path):
        self.path = path
    def parse(self, visitor: FastqVisitor):
        with open_file(str(self.path), "rt") as f:
            current_record_visitor = None
            callback = SimpleCallback()
            in_seq=True
            num_seq_lines=0
            for line in f:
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
                elif current_record_visitor is not None:
                    if in_seq:
                        current_record_visitor.visit_seq(seq=line.strip())
                        num_seq_lines+=1
                    else:
                        current_record_visitor.visit_quals(seq=line.strip())
                        num_seq_lines-=1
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


class FastqRecordGenerator:
    def __init__(self, parser: FastqParser, include_ids: Set[str]| None = None,  exclude_ids: Set[str]| None = None, quality_codec=FastqQualityCodec.SANGER):
        self.parser = parser
        self.quality_codec = quality_codec
        self.include_ids = include_ids
        self.exclude_ids = exclude_ids
        self.queue = queue.Queue()
        self.thread = threading.Thread(target=self._parse)
        self.thread.start()

    def _parse(self):
        yielding_visitor = YieldingFastqVisitor(self.queue,quality_codec = self.quality_codec)
        class AdapterVisitor(FastqVisitor):
        
            def __init__(self, include_ids: Set[str]| None, exclude_ids: Set[str]| None, delegate: FastqVisitor):
                self.include_ids = include_ids
                self.exclude_ids = exclude_ids
                self._delegate = delegate
                pass

            def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment:str|None) ->FastqRecordVisitor | None:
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

    def __iter__(self) -> Iterator[FastqRecord]:
        while True:
            record = self.queue.get()
            if record is STOP:
                break
            yield record
    

    
        

    

class YieldingFastqVisitor(FastqVisitor, FastqRecordVisitor):

    def __init__(self,queue: queue.Queue, quality_codec=FastqQualityCodec.SANGER):
        self.current_record_visitor = None
        self.queue = queue
        self.quality_codec = quality_codec
    def visit_def_line(self, callback: FastqVisitorCallback, id: str, comment: str|None) -> FastqRecordVisitor | None:
        
        self.current_id=id
        self.current_comment=comment
        self.current_callback = callback
        self.current_sequence = ""
        self.current_qualities=""
        return self
    def visit_seq(self, seq: str):
        self.current_sequence += seq
    def visit_quals(self, seq: str):
        self.current_qualities += seq
    def visit_record_end(self):
        record = FastqRecord(self.current_id, NucleotideSequence.of(self.current_sequence),  self.quality_codec.decode(self.current_qualities), self.current_comment,)
        self.queue.put(record)
        
    
    def visit_end(self):
        self.queue.put(STOP)

    def halted(self):
        self.queue.put(STOP)


def iterate_fastq_records(path: Path, 
                          include_ids: Set[str]| None = None,
                          
                          exclude_ids: Set[str]| None = None,
                          quality_codec=FastqQualityCodec.SANGER
                          ):
 
    return FastqRecordGenerator(FastqFileParser(path), \
                                include_ids=include_ids, \
                                    exclude_ids=exclude_ids, quality_codec=quality_codec)



    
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
        self.fh = open_file(f"file://{self.path}", mode="wt")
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
        

    
   