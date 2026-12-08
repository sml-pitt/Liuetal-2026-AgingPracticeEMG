classdef obsolete_legDatType
    %enum class for predefined outlier removal method
    enumeration
        bothLegs %load data for each muscle for each leg, this corresponds to flip == 1
        asym %load data for asym between legs for each muscle, this corresponds to flip == 2
    end
end