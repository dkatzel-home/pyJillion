

from pyjillion.nuc import NucleotideSequence
from pyjillion.region import Region
from typing import Any, Callable, Iterator, Protocol, TypeAlias
from collections.abc import Generator, Set
from pathlib import Path
import queue
import threading
from pyjillion.utils import open_file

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
    def __init__(self):
        self.value = False

    def halt(self):
        self.value = True   
class FastaFileParser(FastaParser):
    def __init__(self, path: Path):
        self.path = path
    def parse(self, visitor: FastaVisitor):
        with open_file(self.path, "rt") as f:
            current_record_visitor = None
            callback = SimpleCallback()
            
            for line in f:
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

    def __iter__(self) -> Iterator[FastaRecord | Sentinel]:
        while True:
            record = self.queue.get()
            if record is STOP:
                break
            yield record
    

    
        

    

class YieldingFastaVisitor(FastaVisitor, FastaRecordVisitor):

    def __init__(self,queue: queue.Queue):
        self.current_record_visitor = None
        self.queue = queue

    def visit_def_line(self, callback: FastaVisitorCallback, id: str, comment: str|None) -> FastaRecordVisitor | None:
        
        self.current_id=id
        self.current_comment=comment
        self.current_callback = callback
        self.current_sequence = ""
        return self
    def visit_body(self, seq: str):
        self.current_sequence += seq

    def visit_record_end(self):
        record = FastaRecord(self.current_id, self.current_sequence, self.current_comment)
        self.queue.put(record)
        
    
    def visit_end(self):
        self.queue.put(STOP)

    def halted(self):
        self.queue.put(STOP)


def iterate_fasta_records(path: Path, 
                          include_ids: Set[str]| None = None,
                          
                          exclude_ids: Set[str]| None = None,
                          ):
 
    return FastaRecordGenerator(FastaFileParser(path), \
                                include_ids=include_ids, \
                                    exclude_ids=exclude_ids)

    
    
    
   