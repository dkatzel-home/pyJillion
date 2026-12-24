# PyJillion

This is a Python port of a subset of classes and functionalities of
the Java Bioinformatics Library [Jillion](https://github.com/JCVenterInstitute/Jillion)
by the original author.

Since Jillion was under development for over 20 years, several file formats
and functions are no longer useful in today's Next-gen sequencing world and 
so those features will get lower priority support when making this port.

## Current Supported Features:

* Nucleotide Object
    * Functions to get complement
    * is the base ambiguous
    * Matching against ambiguity codes
    * Supports gap characters in Consed format

* Nucleotide Sequence manipulation
    * trim sequence
    * reverse complement
    * append/ insert/ prepend bases
    * remove bases
    * ungap
    * compute ungapped length
    * compute ungapped offset
    * multiple implementations of `NucleotideSequence` Protocol for more efficient computations
* Quality Sequence manipulation
    * trim sequence
    * reverse
    * append/ insert/ prepend qualities
    * remove qualities
    
* Region object for specifiying start and end positions used for gene coordinates, trim coordinates etc, ( Java Jillion's `Range` object)
    * Supports zero-base, residue based and space-based coordinate systems
    * RegionBuilder for mutable version
    * Supports merging, intersection and other Set arithmetic 
* Offsets Object for compactly storing offset positions in a sequence
    * Used for storing gap offsets, and other ambiguity positions
    * Supports Set arithmetic
* DataStore
    * Implementations to mimic a Dict[string][T] but some might require file traversals and extra parsing
        to save memory
    * DataStoreProviderHints Enum to tell DataStore factory methods your usecases and desired needs
      so that the correct implementation that balances performance vs memory use is chosen.
* Fasta
    * Reading raw and compressed files
    * Writing
        * raw and compressed files (.fasta, .fasta.gz)
        * Supports Writing Fasta Index (.fai)
    * Iterating/ Yielding over file
        * Include/Exclude support
    * Supports Visitor Pattern for easy file traversal
    * FastaDataStore 
        * Include/Exclude id support
        * Arbitrary lambda filtering (example exclude any sequence < 50 bp )
        * Multiple implementations
            * Default (all in memory stored as a `dict`)
            * Indexed - stores the file offsets only and will seek and reparse just that record when asked for
            
    
* Fastq
    * Reading raw and compressed fiiles
    * Writing raw and compressed files
    * Iterating/ Yielding over file
    * Include/Exclude support
    * Supports Visitor Pattern for easy file traversal
    * Supported Quality Encodings:
        * SANGER (default)
        * Legacy ILLUMINA
        * Legacy SOLEXA
    * FastqDataStore 
        * Include/Exclude id support
        * Arbitrary lambda filtering (example exclude any sequence < 50 bp )
        * Multiple implementations
            * Default (all in memory stored as a `dict`)
            * Indexed - stores the file offsets only and will seek and reparse just that record when asked for
            * Iteration Only - doesn't store anything except file path, each call to length or get record by id will require a re-parse of the fastq file to find the desired record (with short circuit)            
* Trimmers
    * Quality Trimmer
        * BWA-like Trimmer 
* Alignments
    * Smith-Waterman (local)
    * Alignment object 
        * Has functions to compute percent identity (with ambiguous matching)
        * Fields for which ungapped regions were aligned

* CIGAR
    * Parse CIGAR String
    * Write out CIGAR Strings
    * Trim CIGAR Strings
