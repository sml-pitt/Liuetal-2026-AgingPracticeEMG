classdef rmQuartOutlierMtd
    %enum class for predefined bad muscle removal method to remove outliers
    %identified as quartiles which are also manually inspected. Specifically The 1st version after removing
    %bad muscle aggressively was manually inspected and makred as
    %y/n/maybe for if they are actually outliers from the raw traces
    enumeration
        y %remove the ones marked as yes in quartile outliers 
        maybe %remove the ones marked as maybe in quartile outliers 
        none %do not remove any data from the quartile outliers
    end
end