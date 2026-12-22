# Don't Read FAI Fasta Index File for DataStores

## Status 

Accepted

## Context

Jillion for Java parses the Fasta index file (if there is one) for an extra
index of Fasta Sequences.  This is in addition to the the other
index of offsets into the Fasta Headers.

The `.fai` format was introduced relatively late into Jillion's developement 
when Samtools came out so Jillion was retrofitted to accept this index as well.

Jillion's fasta datastores also implemented a `SequenceDataStore` interface
that would return JUST the sequence of an id but not the entire fasta record with 
its ID and comments.  This was the only place that the fai index was used since
the file offsets into the index were for the start of the sequence body.

If the user wanted to randomly access a whole fasta record the fai index could not be used
because we don't know how far back to seek to get the complete defline.

## Decision

The Decision in this Python Port was to not read fasta indexes when making the 
file offset index impelementations of `FastaDataStore` because as of this writing,
we don't have a similar `SequenceDataStore` Protocol that needs implementing so there
are no usecases for just fetching the sequence.  This will also speed up runtime since we don't have 
to parse an additional file and all the implementations would have still needed to parse
the full fasta to build the offset index anyway.

The FastaWriter will still write an index if that flag is set for downstream tools to use.

## Consequences

None the current file offset dictionaries used are sufficient for random access of
FastaRecords with the id and comments as well as the sequence.