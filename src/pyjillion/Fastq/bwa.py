from pyjillion.qual import QualityTrimmer, PhredQuality, QualitySequence
from pyjillion.region import Region
class BwaQualityTrimmer(QualityTrimmer):
    def __init__(self, quality_threshold: int|PhredQuality=20):
        """Create a new instance of BwaQualityTrimmer
        with the given  quality threshold.  The quality threshold is the 
        same value as the bwa -q option.
        """
        if isinstance(quality_threshold, PhredQuality):
            self.quality_threshold = quality_threshold.value
        else:
            self.quality_threshold = quality_threshold
    def compute_good_quality_region(self, quals:QualitySequence)->Region:
        good_quality_window_length = len(quals)
        # since BWA trimming is used on
		# fastq data, fastq quality profile
		# is starts off good then gets worse
		# so we only really have to look at the 5' end
		# since the beginning of the read should 
		# be the best quality.
        iter = quals.iter_raw_reversed()
        badness_factor=0
        worst_score=0
        current_length=good_quality_window_length
        while badness_factor >=0 and (q :=next(iter, None)) is not None:
            badness_factor +=self.quality_threshold - q

            if badness_factor > worst_score:
                 worst_score = badness_factor
                 good_quality_window_length = current_length
            
            current_length -=1
        if current_length ==0:
            # no good quality 
            return Region(0,-1)
        return Region.of_length(good_quality_window_length)