function [mua] = get_H2O_props(lam) 
% 
% function [mua] = get_water_properties(lam) 
% 
% The objective of this function is to retrieve optical absorption of water
% for a desired wavelength. The data is obtained from Kou 1993 and Pope
% 1997 (listed in omlc.org) and saved into a vector that is saved as 
% "water_opticalProperties.mat". This function loads this .mat file and
% proceeds to extrapolate the absorption coefficient values for the
% wavelength specified. 
% 
% INPUT:
%   lam - wavelength (nm) 
% 
% OUTPUT:
%   mua - absorption coefficient (cm^-1)
% 
% Example:
%   To extract absorption coefficient of water at 1064 nm, call: 
%       mua = get_H2O_props(1064) 
% 
% Author: Vinoin Devpaul Vincely (08/24/2021)

load water_opticalProperties.mat; 

temp = kou_1993; clear kou_1993;
[~,uniInd] = unique(temp(:,1));  %keyboard
kou_1993(:,1) = temp(uniInd, 1); 
kou_1993(:,2) = temp(uniInd, 2); 

if min(lam) > min(kou_1993(:,1)) && max(lam) <= max(kou_1993(:,1))
    mua = interp1(kou_1993(:,1), kou_1993(:,2), lam, 'spline'); 
elseif  min(lam) >= 300 && max(lam) < 667
    mua = interp1(pope_1997(:,1), pope_1997(:,2), lam, 'spline'); 
else 
    error('"get_H2O_props.m" has not been optimized for the wavelength you have specified! Only use wavelengths [300-2500].');    
end 







