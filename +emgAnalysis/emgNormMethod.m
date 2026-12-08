classdef emgNormMethod
    %enum class for predefined normalization method, the normalization
    %makes data into % unit instead of Voltage and it stretches the data
    %such that 100% is the max of a predefined condition and 0% is the min
    %of that condition.
    enumeration
        OGBase %normalize against last 40 strides of OGBase
        TMBase %normalize against last 40 strides of TMBase
        TMFast %last 40 strides of TMFast
    end
end