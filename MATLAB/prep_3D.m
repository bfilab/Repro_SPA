%Generate images for 3D

US_files = dir('*US.mat');
load(US_files(1).name);

PA_files = dir('*PA.mat');
load(PA_files(1).name);

ROI_files = dir('*ROI.mat');
load(ROI_files(1).name);
load('2025-07-24_collagen_3D.mat');

startframe = 100;
endframe = 189;
US_data = US_small(:,:,startframe:endframe);
ROI_data = ROIs(:,:,startframe:endframe);
frames = endframe - startframe + 1;
c_max = max(unmix_collagen,[],'all');

date_str = string(datetime(datetime,'Format','yyyy-MM-dd'));
dir_3D = strcat(date_str,"_US3D");
if ~exist(dir_3D,'dir')
    mkdir(dir_3D);
end
this_dir = cd(dir_3D);



%Scale everything to [0 1]
% US_small = US_small ./ 255;
% unmix_collagen = unmix_collagen ./ 255;

for i = 1:frames

        ROI = ROI_data(:,:,i);
        imwrite(US_data(:,:,i).*ROI,gray(255),sprintf('US %d.png',i));
        % fig = figure; 
        % imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,i).*ROI); 
        % colormap(gray);
        % axis image
        % xticks([]);
        % yticks([]);
        % exportgraphics(gca, sprintf('US %d.png',i), 'ContentType', 'vector');
        % close(fig);

        
end

cd(this_dir)
dir_3D = strcat(date_str,"_Collagen3D");
if ~exist(dir_3D,'dir')
    mkdir(dir_3D);
end
this_dir = cd(dir_3D);

for i = 1:frames
        
        ROI = ROI_data(:,:,i);
        imwrite(round(unmix_collagen(:,:,i)).*ROI,gray(255),sprintf('Collagen %d.png',i));
        % fig = figure; 
        % imagesc(PAWidthAxis, PADepthAxis, unmix_collagen(:,:,i).*ROI); 
        % colormap(gray);
        % axis image
        % xticks([]);
        % yticks([]);
        % exportgraphics(gca, sprintf('Collagen %d.png',i), 'ContentType', 'vector');
        % close(fig);
end

cd(this_dir);