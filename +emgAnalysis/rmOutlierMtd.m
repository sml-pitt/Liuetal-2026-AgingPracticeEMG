classdef rmOutlierMtd
    %enum class for predefined outlier or bad muscle removal method
    enumeration
        none %do not remove any data
        hardCut3 %hard cutoff to nan data that's beyond [-3,3]
        threeMAD %nan data that's outside of 3 mad of median
        threeSD %nan data that's outside of 3SD of mean
        quartile %remove 1.5x quartile (most stringent)
    end
end