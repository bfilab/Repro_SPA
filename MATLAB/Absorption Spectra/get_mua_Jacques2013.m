function [mua, tissue] = get_mua_Jacques2013(n, lam) 
% 
% function [mua, tissue] = get_mua_Jacques2013(n, lam, runSaveData) 
%
% The objective of this code is to get the optical properties for various
% tissue types described in Jacques 2013. This code saves a .mat file 
% containing this data and then proceeds to extract absorption coefficeint
% values (in cm^-1) for the specified wavelength using the tissue fit 
% equation described in the paper.
% 
% INPUT:
%   n   - Tag for tissue type 
%   lam - desired wavelength (nm) 
% 
% To view the tag numbers and their corresponding tissue values run the
% following command: "load Jacques2013_tissue.mat tag" 
% 
% OUTPUT: 
%   mua - absorption coefficient (cm^-1)
%   tissue - tag of the tissue
% 
% Example: 
%   To extract absorption coefficient of breast tissue from Tromberg et al 
%   1997 at 1064 nm, call:
%       [mua, tag] = get_mua_Jacques2013(1, 1064); 
% 
% Author: Vinoin Devpaul Vincely (08/24/2021)
% Edited: Andrew Markel (8/25/2021)
% Major edit: separated values for oxy and deoxy hemoglobin absorption

% ============= Saving .mat file ===============
if ~exist('Jacques2013_tissue.mat' ,'file') 
    save_tissue_mat_file;
    fprintf('\nData file saved!\n'); 
else 
    load Jacques2013_tissue.mat; 
end 

muaOxyL = get_mua_for_Oxy_DeOxy_Hb(lam,1);
muaDeoxyL = get_mua_for_Oxy_DeOxy_Hb(lam,2);

% =========== Equations for mua calculation =========

muaH2OL = get_H2O_props(lam);
muaMelano = (1.7e12).*(lam.^(-3.48)); % The equation is retrieved from omlc.org

tissue = tag{n}; 
B = Jacques2013_data(n,3)/100; % blood volume fraction x 100% (assuming 150 g HGb L^-1 blood)
S = Jacques2013_data(n,4)/100; % Oxygen Saturation of HGb x 100% 
W = Jacques2013_data(n,5)/100; % water volume fraction x 100%
F = Jacques2013_data(n,6)/100; % fat content
M = Jacques2013_data(n,7)/100; % melanosome volume fraction x 100%
% keyboard
mua = (B*S).*muaOxyL + (B*(1-S)).*muaDeoxyL + W.*muaH2OL + M.*muaMelano; 
% This is not the complete equation. 

end 



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% =================== IF .mat files not found ===========================

function [] = save_tissue_mat_file()

na = 0; 

Jacques2013_data = [1 23.6 1.02 67.6 14.4 65.6 0; 
2 24.2 1.04 75.5 29.2 51.7 0;
3 34.0 1.46 68.0 na na 0;
4  16.0 0.69 62.6 6.0 74.0 0
5  15.7 0.67 66.4 14.5 58.0 0
6  41.0 1.76 61.1 41.0 39.0 0
7 12.5 0.54 76.0 11.0 69.0 0
8 4.7 0.20 39.0 65.0 0 0
9  0 0 0 na na 2.50
10 1.1 0.05 75.7 na na 1.65
11 7.9 0.34 98.5 21.4 27.7 0.87
12 8.2 0.35 96.2 na na 1.98
13 9.6 0.41 99.2 26.1 22.5 1.15
14 2.7 0.12 99.3 16.6 18.7 1.65
15 117.0 5.03 64.1 na na na
16 78.0 3.35 64.1 na na na
17 84.0 3.61 69.0 na na na
18 39.7 1.71 58.7 na na 0
19 64.7 2.78 70.0 na na 0
20 215.0 9.24 76.0 na na 0
21  119.0 5.11 80.0 na na 0
22  340.0 14.61 70.0 na na 0
23  51.0 2.19 50.0 na na 0
24  100.1 4.30 na na na 0
25  58.2 2.50 na na na 0
26  87.3 3.75 60.7 na na 0
27  71.0 3.05 59.0 na na 0
28  65.0 2.79 na na na 0
29  32.9 1.42 na na na 0
30  160.6 6.90 na na na 0
31  1355.5 58.25 na na na 0
32  1151.9 49.50 na na na 0
33  723.7 31.10 na na na 0
34  214.1 9.20 na na na 0
35  151.3 6.50 na na na 0
36  27.0 1.16 na na na 0
37  216.4 9.30 na na na 0
38  36.4 1.57 na na na 0
39  17.7 0.76 na na na 0
40  60.7 2.61 na na na 0
41  31.6 1.36 na na na 0
42  69.8 3.00 na na na 0
43  274.6 11.80 na na na 0
44  300.2 12.90 na na na 0
45  74.0 3.18 na na na 0
46  131.5 5.65 na na na 0
47  1.0 0.04 na na na 0
% ============== Krsitie's values
% # C   B   S  W  F  M
48  na 1.57 99 57 na 4.3
49  na 0.76 90 23 na na
50  na 1.16 69 70 na na    
51  na 49.5 59 71 na na]; 

tag = {'Breast, normal (Tromberg et al 1997)', 'Breast, normal (Bevilacqua et al 2000)',  'Breast, normal (Durduran et al 2002)', ...
'Breast, normal (Jakubowski et al 2004)', 'Breast, normal (Spinelli et al 2004)', 'Breast, tumor (Jakubowski et al 2004)', ...
'Abdomen (Jakubowski et al 2004)', 'Dermis (Choudhury et al 2010)', 'Epidermis (Choudhury et al 2010)', ...
'Skin I–II (500–600 nm) (Tseng et al 2011)', 'Skin I–II (600–1000 nm) (Tseng et al 2011)', 'Skin III–IV (500–600 nm) (Tseng et al 2011)', ...
'Skin III–IV (600–1000 nm) (Tseng et al 2011)', 'Skin V–VI (600–1000 nm) (Tseng et al 2011)', 'Forearm (Matcher et al 1997)', ...
'Head (Matcher et al 1997)', 'Calf (Matcher et al 1997)', 'Neonatal brain (Zhao et al 2004)', 'Neonatal brain (Ijichi et al 2005)', ...
'Prostate (Svensson 2007)', 'Canine bowel (Solonenko et al 2002)', 'Canine kidney (Solonenko et al 2002)', 'Canine prostate (Solonenko et al 2002)', ...
'Canine myocardium (Eliasen et al 1982)', 'Rat brain cortex (Todd et al 1992)', 'Rat brain cortex (Abookasis et al 2009)', ...
'Rat brain cortex normal (O’Sullivan et al 2012)', 'Rat brain cortex occluded (O’Sullivan et al 2012)', 'Sheep&horse brain (Weaver et al 1989)', ...
'Sheep&horse heart (Weaver et al 1989)', 'Sheep&horse lung (Weaver et al 1989)', 'Sheep&horse liver (Weaver et al 1989)', ...
'Sheep&horse kidney (Weaver et al 1989)', 'Sheep&horse small intestine (Weaver et al 1989)', 'Sheep&horse large intestine (Weaver et al 1989)', ...
'Sheep&horse muscle (Weaver et al 1989)', 'Sheep&horse tongue (Weaver et al 1989)', 'Sheep&horse skin (Weaver et al 1989)', ...
'Sheep&horse subcut. fat (Weaver et al 1989)', 'Sheep&horse omental fat (Weaver et al 1989)', 'Sheep&horse cortical bone (Weaver et al 1989)', ...
'Sheep&horse rib bone (Weaver et al 1989)', 'Sheep&horse adrenal (Weaver et al 1989)', 'Sheep&horse pancreas (Weaver et al 1989)', ...
'Sheep&horse ovary (Weaver et al 1989)', 'Sheep&horse uterus (Weaver et al 1989)', 'Sheep&horse mammary (Weaver et al 1989)', ...
'Kristie - Skin', 'Kristie - SAT', 'Kristie - Muscle', 'Kristie - placenta (liver)'}; 


save('../../MATLAB/Jacques2013_tissue.mat');

end 