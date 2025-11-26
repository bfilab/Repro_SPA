function [data] = extract_PlateReader_data(filename)
% 
% function [data] = extract_PlateReader_data(filename)
% 
% The objective of this function is to extract the data collected using the
% Plate Reader. The data is stored into "data" vector whose first column is
% the wavelengths at which the data was collected and the other columns
% correspond to the OD data of the sample. The total number of columns = 
% number of wells + 1. 
% 
% OUTPUT:
%   data - nL X nW (nL - number of wavelength, nW - number of wells)
% 
% Author: Vinoin Vincely 
% Lase Edit: 07/08/2021

fid = fopen(filename);
numWells = 96+2; 

str = ''; 
for c = 1:numWells
    str = strcat(str, '%f	'); 
end 
parsed = textscan(fid, str, 'HeaderLines', 1);

% keyboard

y = 1;
for c = 1:numWells
    if ~isnan(mean(parsed{:,c}))
        inds(y) = c;
        y = y + 1;
    end 
end
    
data(:,1) = parsed{:,1}; 
for c = 3:length(inds) 
    data(:,c-1) = parsed{:,c};
end

% keyboard