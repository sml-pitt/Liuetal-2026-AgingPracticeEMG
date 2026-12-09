function cos = obsolete_cosine_nan(data1, data2)
%[Input] 
%   - data1 and data2: 2 data matrices with the same height, will do column wise cosine
%       data2 is OPTIONAL, if not provided will do column wise cosine of
%       columns in data1
%[Output]
%   - cos = cosine btween the 2 data input with nan values removed, the
%   output is of size x_col x y_col
    if nargin == 1
        data2 = data1;
    end
    nanloc = any(isnan(data1),2) | any(isnan(data2),2);
    cos = cosine(data1(~nanloc,:),data2(~nanloc,:)); %calling Pablo's cosine function
end