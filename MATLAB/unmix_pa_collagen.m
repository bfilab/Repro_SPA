%Spectral unmixing for collagen and water
%Andrew Markel 2023

clear all
%close all

%% Algorithm Settings
%Parameter to decide which substances to consider in spectral unmixing
Blood = true;
Collagen = true;
Water = false;
Normal = true; 
MaxNormal = false; %Don't use, works better with range normalization

%ROI parameter styles (ALL FALSE)
Box = false;
Noise = false;
Mask = false;
RedoROI = false;
RedoNROI = false;

%Flucence correction style
FrameFluence = false;

%Analysis Options
UnmixFrame = false;
UnmixROI = false;
ReproCollagen = false;
Phantom = false;

%% Define Variables
addpath(genpath('D:\Andrew Publications\Photoacoustics 2025\Repro_SPA\'));

date_str = string(datetime(datetime,'Format','yyyy-MM-dd'));
%date_str = strcat(date_str,'-cbw-non-normal');
%date_str = datetime('today','Format','yyyy-mm-dd');

%Define important project variables
%Wavelengths used in spectral unmixing
W = [690 750 850 910 940];
%W = [690,750,810,850,900,910,930,940,950];
%W = [690:940];
waves = length(W);

%Structuring arrays for table
ID = [];
Type = [""];
Organ = [{""}];
Concentration = [];
Quantity = [];
if Blood
    Oxygenation = [];
end

if Phantom
    % project_dir = "C:\Users\amarkel\Box\Imaging Data\Phantoms\Viraj Gelatin Slab\Validation 3";
    % S = ["\5p gelatin","\10p gelatin","\15p gelatin"];
    % %S = ["\5mg_mL","\10mg_mL","\20mg_mL","\40mg_mL","\80mg_mL"];
    % %S = ["\Test","\Test"];
    % P = [1:30;
    %     1:30;
    %     1:30];
    %P = [1:30;1:30];
    project_dir = "D:\Andrew Publications\Photoacoustics 2025\";
    S = ["\KO\M1064"];
    P = [100:189];
else

    
    project_dir = "D:\Andrew Publications\Photoacoustics 2025\";
    %Define each specimen to be processed
    H = dir(strcat(project_dir,'\Het'));
    K = dir(strcat(project_dir,'\KO'));
    hets = 0;
    S = [];
    for h = 1:length(H)
        this_name = convertCharsToStrings(H(h).name);
        if this_name == "G0_3" || this_name == "G0_6" || ... 
            this_name == "." || this_name == ".."
            continue;
        end
        S = [S,strcat('\Het\',this_name)];
        hets = hets+1;
    end
    for k = 1:length(K)
        this_name = convertCharsToStrings(K(k).name);
        if this_name == "G3_3" || this_name == "." || ...
                this_name == "M1033" || this_name == ".."
            continue;
        end
        S = [S,strcat('\KO\',this_name)];   
    end
    %hets = 1;
    %S = ["\Het\M949"];
    P = zeros(length(S),4);


    %Determine plane locations based on animal IDs in table
    cd(project_dir);
    P_table = readtable('Repro_SPA/anatomy_frames.csv');
    
end


%% Gather Absorption Spectra
%Change directories to download absorption spectra
spectra_dir = 'Repro_SPA\MATLAB\Absorption Spectra\'
cd(spectra_dir);
if Collagen
    %Load collagen and water spectra
    % manually change indices that correspond to your data
    cdata = importdata('collagen_plotread_Sekar2017.txt');
    cwaves = cdata(:,1);
    cindex = zeros(1,waves);
    
    for w = 1:waves
        cindex(w) = find(cwaves == W(w));
    end
    
    %collagen absorption spectra from Sekar et al. 
    collagen_mua = cdata(cindex,2); %Attenuation coefficient mu in cm-1
    %Convert to molar attenuation coefficient 
    %Using the sample density in Sekaret al. 0.206 g/cm3 = 206 g/L
    %And the molecular weight of collagen 300kDa = 300000 g/mol
    collagen_e = collagen_mua * 300000 / 206; 
    %Multiply by molar mass of collagen (g/mol) and divide by sample density (g/L)
    %To get units of [L/(cm*mol) = 1/(cm * M)]

    if Normal
        if MaxNormal
            collagen_e = collagen_e/max(collagen_e);
        else
            collagen_e = (collagen_e - min(collagen_e))/(max(collagen_e)-min(collagen_e));
        end

    end
end

if Water
    water_mua = get_H2O_props(W);
    water_e = water_mua * 18.02 / 997; 

    if Normal
        if MaxNormal
            water_e = water_e/max(water_e);
        else
            water_e = (water_e - min(water_e))/(max(water_e)-min(water_e));
        end
    end
    %Multiply by molar mass of water (g/mol) and divide by mass density (g/L)
end 

if Blood
    HbO_e = get_e_for_Oxy_DeOxy_Hb(W, 1);

    Hb_e = get_e_for_Oxy_DeOxy_Hb(W, 2);

    if Normal
        if MaxNormal
            HbO_e = HbO_e/max(HbO_e);
            Hb_e = Hb_e/max(Hb_e);
        else
            HbO_e = (HbO_e - min(HbO_e))/(max(HbO_e)-min(HbO_e));
            Hb_e = (Hb_e - min(Hb_e))/(max(Hb_e)-min(Hb_e));
        end
    end
    %Divide by mass concentration of Hb in blood
    %150g/L = 0.15g/cc
    %HbO_e = HbO_mua/0.15;
    %Hb_e = Hb_mua/0.15;
end

if Blood && Collagen && Water
    
    if Normal
        if MaxNormal
            date_str = strcat(date_str,'-cbw-max-normal');
        else 
            date_str = strcat(date_str,'-cbw-range-normal');
        end
    else
        date_str = strcat(date_str,'-cbw-non-normal');
    end

    %Compile into data matrix 
    A = zeros(4,waves);
    A(1,:) = collagen_e;
    A(2,:) = water_e;
    A(3,:) = Hb_e;
    A(4,:) = HbO_e;

    B = ["Collagen","Water","Hb","HbO2"];

    % figure;
    % plot(W,collagen_e,'k');
    % hold on
    % plot(W,water_e,'c');
    % plot(W,Hb_e,'b');
    % plot(W,HbO_e,'r');
    % hold off
    % ylabel('Molar extinction coefficient (cm^{2}/g)')
    % xlabel('Wavelength of light (nm)');
    % legend('Collagen','Water','Hb','HbO_{2}');

     
elseif ~Blood && Collagen && Water

    if Normal
        if MaxNormal
            date_str = strcat(date_str,'-cw-max-normal');
        else 
            date_str = strcat(date_str,'-cw-range-normal');
        end
    else
        date_str = strcat(date_str,'-cw-non-normal');
    end

    %Compile into data matrix 
    A = zeros(2,waves);
    A(1,:) = collagen_e;
    A(2,:) = water_e;

    B = ["Collagen","Water"];
  
    
    % figure;
    % semilogy(W,collagen_e,'k');
    % hold on
    % semilogy(W,water_e,'b');
    % hold off
    % ylabel('Mass absorption coefficient (cm^{2}/g)')
    % xlabel('Wavelength of light (nm)');
    % %xlim([860 960]);
    % legend('Collagen','Water','Location','north');
elseif Blood && ~Collagen && ~Water

    if Normal
        if MaxNormal
            date_str = strcat(date_str,'-b-max-normal');
        else 
            date_str = strcat(date_str,'-b-range-normal');
        end
    else
        date_str = strcat(date_str,'-b-non-normal');
    end

    A = zeros(2,waves);
    A(1,:) = Hb_e;
    A(2,:) = HbO_e;

    B = ["Hb","HbO2"];

%             figure;
%             semilogy(W,Hb_e,'b');
%             hold on
%             semilogy(W,HbO_e,'r');
%             hold off
%             ylabel('Molar attenuation coefficient (cm^{2}/mol)')
%             xlabel('Wavelength of light (nm)');
%             legend('Hb','HbO_{2}');

elseif  Blood && Collagen && ~Water

    if Normal
        if MaxNormal
            date_str = strcat(date_str,'-cb-max-normal');
        else 
            date_str = strcat(date_str,'-cb-range-normal');
        end
    else
        date_str = strcat(date_str,'-cb-non-normal');
    end

    %Compile into data matrix 
    A = zeros(3,waves);
    A(1,:) = collagen_e;
    A(2,:) = Hb_e;
    A(3,:) = HbO_e;

    B = ["Collagen","Hb","HbO2"];

    % figure;
    % plot(W,collagen_e,'k');
    % hold on
    % %semilogy(W,water_e,'c');
    % plot(W,Hb_e,'b');
    % plot(W,HbO_e,'r');
    % hold off
    % ylabel('Normalized absorption coefficient (a.u.)')
    % xlabel('Wavelength of light (nm)');
    % legend('Collagen','Hb','HbO_{2}');
    
elseif ~Blood && Collagen && ~Water

    if Normal
        if MaxNormal
            date_str = strcat(date_str,'-c-max-normal');
        else 
            date_str = strcat(date_str,'-c-range-normal');
        end
    else
        date_str = strcat(date_str,'-c-non-normal');
    end

    %Compile into data matrix 
    A = zeros(1,waves);
    A(1,:) = collagen_e;

    B = ["Collagen"];

elseif ~Blood && ~Collagen && Water

    if Normal
        if MaxNormal
            date_str = strcat(date_str,'-w-max-normal');
        else 
            date_str = strcat(date_str,'-w-range-normal');
        end
    else
        date_str = strcat(date_str,'-w-non-normal');
    end

    %Compile into data matrix 
    A = zeros(1,waves);
    A(1,:) = water_e;

    B = ["Water"];

elseif Blood && ~Collagen && Water

    if Normal
        if MaxNormal
            date_str = strcat(date_str,'-bw-max-normal');
        else 
            date_str = strcat(date_str,'-bw-range-normal');
        end
    else
        date_str = strcat(date_str,'-bw-non-normal');
    end

    %Compile into data matrix 
    A = zeros(3,waves);
    A(1,:) = water_e;
    A(2,:) = Hb_e;
    A(3,:) = HbO_e;

    B = ["Water","Hb","HbO2"];
else
    fprintf('UNMIXING HELP')

    
end

%Preallocate variables to store values for later analysis
LR_tot_all = zeros([size(P),4]);
LR_avg_all = zeros([size(P),4]);
LR_tot = zeros(size(P));
LR_avg = zeros(size(P));
O2_avg = zeros(size(P));
studies = length(S);
planes = size(P,2);

%Create table for logging fluence values at various wavelengths
var_names = ["ID","Type"];
var_types = {'string','string'};
for w = 1:waves
    var_names(2+w) = strcat('PA_',num2str(W(w)));
    var_types(2+w) = {'double'};
end
Fluences = table('Size',[studies,length(var_names)],'VariableTypes',...
    var_types,'VariableNames',var_names);
 

for s = 1:studies
    %% Pre allocate some variables
    %Define study identifiers
    study = convertStringsToChars(S(s));
    
    switch study(2)
        case 'H'
            Fluences.Type(s) = 'Normal';
            s_ID = study(6:end);
            Fluences.ID(s) = s_ID;
        case 'K'
            Fluences.Type(s) = 'Prolapse';
            s_ID = study(5:end);
            Fluences.ID(s) = s_ID;   
        otherwise
            s_ID = study(2:end);
    end

    %Fill P with P_table values if it matches the ID
    if ~Phantom
        for i = 1:length(P_table.ID)
            %i
            if strcmp(P_table.ID{i},s_ID)
                P(s,:) = P_table{i,2:5}
                break;
            end
        end
    end


    %Boolean parameters, do not change!
    ROIchange = false;
    NROIchange = false;
    
    %Define the directory for the current sample and go there
    study_dir = strcat(project_dir,study);
    cd(study_dir);
    study_split = split(study,'\');
    this_id = convertCharsToStrings(study_split{end});

    %ID = [ID; this_id];
    
    %Load in US data for overlay and dimensions
    file = dir('*_US.mat');
    load(file.name);
    fname = file.name(1:end-7);
    
    %Generate Matrix for unmixing data 
    [samples, lines, frames] = size(US_small);
    pixels = samples*lines;
    M = zeros(pixels, waves, planes);
    unmix_collagen = zeros(samples,lines,planes);

    if Mask
            im_masks = ones(samples, lines, frames);
            im_check = ones(samples,lines,frames,waves);
    end

    if Noise
        file = dir('*_Noise.mat');
        if size(file,1) == 0  || RedoNROI
            %Preallocate data for ROIs
            NROIs = zeros(samples, lines, frames,waves);
            NXi = cell(frames,waves);
            NYi = cell(frames,waves);
        else
            load(file(1).name);
        end
    end

    %Initialize concentration matrix
    C = zeros(pixels,length(B),planes);    
    
    %Load PA data from imaging plane for all wavelengths
    for w = 1:waves
        
        %fetch current wavelength
        wave = W(w);

        %Save current directory and move into the wavelength directory
        cd(num2str(wave));

        %Load PA data 
        file = dir('*_PA.mat');
        load(file(1).name);
        %[samples, lines, frames] = size(PA);
            
        for p = 1:planes


            plane = P(s,p);
            if plane > frames
                break
            end
            
            %% Noise Region selection
            if Noise               
                NROI = NROIs(:,:,plane,w);
                if sum(NROI,'all') == 0  || RedoNROI  
                    %Trigger ROIchange
                    if ~NROIchange
                        NROIchange = true;
                    end
                    
                    %Display image and trace ROI
                    fig = figure; 
                    PA_plane = PA(:,:,plane);
                    imagesc(PAWidthAxis, PADepthAxis, ...
                        20*log10(PA_plane/max(PA_plane,[],'all')), [-55 0]); 
                    colormap(hot);
                    %colorbar
                    axis image
                    hold on
                    title(['Noise ROI for ',this_id,' frame ',num2str(plane)]);
                    [NROI, Nxi, Nyi] = roipoly;
                    plot_roi(gca,[Nxi Nyi]);
                    hold off
                    close(fig);
                    
                    %saveas(gcf,sprintf('US %d.png',plane));
                    
                    NROIs(:,:,plane,w) = NROI;
                    NXi(plane,w) = {Nxi};
                    NYi(plane,w) = {Nyi};

%                     fig = figure;
%                     imagesc(PAWidthAxis, PADepthAxis, ...
%                         PA_plane > mean(PA_plane(find(NROI)),'all')); 
                end


            end

            if planes == 1 && ~FrameFluence
                %Average all frames
                PA_frame = mean(PA,3);
                %disp('avg');
            else
                %Define frame
                frame = plane;
                PA_frame = PA(:,:,frame);
                %disp('frame');
            end

            %import energy file
            efile = dir('*.txt');
            E = import_fluence(efile(1).name);
            
            %For extracting for a single frame:
            if FrameFluence
                %Every frame uses 4 pulses, average them
                low = (frame - 1)*4 + 1;
                high = frame*4;
                if high > size(E,1)
                    while high > size(E,1)
                        high = high - 1;
                        if high == low
                            break
                        end
                    end
                end
                        
                energy_avg = mean(E(low:high,2))*1000; %Avg energy in mJ
                fluence = energy_avg/0.51; %Divide by area of the beam for 
                %fluence in mJ/cm^2
            else
                %For averaging the whole imaging session
                fluence = mean(E(:,2))*1000/0.51; %Fluence in mJ/cm^2
            end
            %{
            figure; 
            imagesc(PA(:,:,frame));
            %}      
            %Reshape, normalize, and add photoacoustic imaging plane to matrix
            Fluences.(strcat('PA_',num2str(W(w))))(s) = fluence;
            M(:,w,p) = reshape(PA_frame,[],1)/fluence;

            %% Edit frame mask based on noise levels
            if Mask
                %Only keep pixels with value higher than average within the
                %Noise ROI
                im_masks(:,:,frame) = im_masks(:,:,frame) .* ...
                    (PA_frame > mean(PA_frame(find(NROI))));

                %Check
                if p == 2
                    im_check(:,:,frame,w) = im_masks(:,:,frame);
                    NROI = im_check(:,:,frame,w);
%                     fig = figure;
%                     imagesc(PAWidthAxis, PADepthAxis, ...
%                         im_check(:,:,frame,w));
%                     title(strcat('Plane ',num2str(plane),' Wave ',num2str(wave)));
                end
            end
        end
        %Return to original directory
        cd(study_dir);
    end

    %Save table of fluences used in unmixing for this study
    %save('Fluences.mat','Fluences');
    savename = strcat(date_str,'-fluences.csv');
    writetable(Fluences(s,:),savename);

    %Linear Inversion
    %initialize variables
    avg_collagen = zeros(1,planes);
    avg_collagen_val = zeros(1,planes);
    tot_collagen = zeros(1,planes);
    avg_water = zeros(1,planes);
    tot_water = zeros(1,planes);
    avg_HbO = zeros(1,planes);
    tot_HbO = zeros(1,planes);
    avg_Hb = zeros(1,planes);
    tot_Hb = zeros(1,planes);
    avg_O2 = zeros(1,planes);

    for p = 1:planes

        plane = P(s,p);
        if plane > frames
            break
        end
       
        %% ROI Selection
        if Box
            if ~Phantom && p == 1
                    ROI = zeros(samples, lines);
                    xi = 0;
                    yi = 0;
            %elseif p == 1 && s == 1
            elseif p == 1
                %if p == 1
                    %Display image and trace ROI
                    fig = figure; 
                    imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,plane)); colormap(gray);
                    axis image
                    hold on
                    title([s_ID,' frame ',num2str(plane)]);
                    [ROI, xi, yi] = roipoly;
                    close(fig);
            end
        else
            if p == 1
                
                file = dir('*_ROI.mat');
                
                if size(file,1) == 0   
                    %Preallocate data for ROIs
                    ROIs = zeros(samples, lines, frames);
                    Xi = cell(frames,1);
                    Yi = cell(frames,1);
                else
                    load(file(1).name);
                end
            end
            
            ROI = ROIs(:,:,plane);
            if sum(ROI,'all') == 0  || RedoROI  
                %Trigger ROIchange
                if ~ROIchange
                    ROIchange = true;
                end
                
                %Display image and trace ROI
                fig = figure; 
                imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,plane)); colormap(gray);
                %colorbar
                axis image
                hold on
                title(strcat('Tissue ROI for ',this_id,' frame ',num2str(plane)));
                [ROI, xi, yi] = roipoly;
                plot_roi(gca,[xi yi]);
                hold off
                close(fig);
                
                %saveas(gcf,sprintf('US %d.png',plane));
                
                ROIs(:,:,plane) = ROI;
                Xi(plane) = {xi};
                Yi(plane) = {yi};
                
            end
        end
        
        %% Unmixing
        roi_index = find(ROI);
        Cp = M(:,:,p)/A;
        %Cp2 = (A'\(M(:,:,p)')).'; %Function Viraj used, equivalent to
        %above
        %Remove zero concentrations
        Cp = max(0,Cp);

        % %Force concentrations to sum to 1
        if size(C,2) == 4
            C(:,:,p) = Cp./max(Cp(:,1) + Cp(:,2) + Cp(:,3) + Cp(:,4));
        elseif size(C,2) == 3
            C(:,:,p) = Cp./max(Cp(:,1) + Cp(:,2) + Cp(:,3));
        elseif size(C,2) == 2
            C(:,:,p) = Cp./max(Cp(:,1) + Cp(:,2));
        elseif size(C,2) == 1
            C(:,:,p) = Cp./max(Cp(:));
        else
            fprintf('Concentration error');
        end
        %C(:,:,p) = Cp;
        %Reshape back to 2D
        

        %% ROI Data Analysis

        if Mask
            im_mask = im_masks(:,:,frame);

            %Sum the area of the mask for average
            %
            Rsum = sum(im_mask .* ROI,'all');
        else
            Rsum = sum(ROI,'all');
        end
        %Calculate values in the ROI
        if Collagen
            bc = find(B == "Collagen");
            collagen_conc = reshape(C(:,bc,p),samples,lines);
            if Mask
                collagen_roi = (collagen_conc.*ROI.*im_mask);
            else
                collagen_roi = (collagen_conc.*ROI); 
            end
            
            %avg_collagen(p) = mean(collagen_roi,'all');
            tot_collagen(p) = sum(collagen_roi,'all');
            avg_collagen(p) = tot_collagen(p)/Rsum;
        end
        %Correction with validation values
        %avg_collagen_val(p) = (avg_collagen(p)-b)./m;
        
        %Calculate values in the ROI
        if Water
            bw = find(B == "Water");
            water_conc = reshape(C(:,bw,p),samples,lines);
            if Mask
                water_roi = (water_conc.*ROI.*im_mask);
            else
                water_roi = (water_conc.*ROI);
            end
            
            %avg_water(p) = mean(water_roi,'all');
            tot_water(p) = sum(water_roi,'all');
            avg_water(p) = tot_water(p)/Rsum;
        end
        
        if Blood
            bhb = find(B == "Hb");
            Hb_conc = reshape(C(:,bhb,p),samples,lines);
               

            bhbo = find(B == "HbO2");
            HbO_conc = reshape(C(:,bhbo,p),samples,lines);
            

            if Mask
                Hb_roi = (Hb_conc.*ROI.*im_mask); 
                HbO_roi = (HbO_conc.*ROI.*im_mask);
            else
                Hb_roi = (Hb_conc.*ROI); 
                HbO_roi = (HbO_conc.*ROI);
            end
            tot_HbO(p) = sum(HbO_roi,'all');
            avg_HbO(p) = tot_HbO(p)/Rsum;

            tot_Hb(p) = sum(Hb_roi,'all');
            avg_Hb(p) = tot_Hb(p)/Rsum;

            R_index = find(ROI);
            R_O2 = zeros(Rsum,1);
            for j = 1:Rsum
                R_j = R_index(j);
                R_O2(j) = HbO_conc(R_j)/(HbO_conc(R_j) + Hb_conc(R_j));
            end
            avg_O2(p) = mean(R_O2,'all');

        end

        if UnmixFrame
            colorscale = 5;

            if Collagen
                figure;
                imagesc(collagen_roi*1000,[0 colorscale]); colormap(turbo);
                colorbar;
                title(sprintf('Collagen content in frame %d',plane));
            end
            
            if Water
                figure;
                imagesc(water_roi,  [0, colorscale]); colormap(turbo);
                colorbar;
                title(sprintf('Water content in frame %d',plane));
            end

            if Blood 
                figure;
                imagesc(Hb_roi,  [0, colorscale]); colormap(turbo);
                colorbar;
                title(sprintf('Hb content in frame %d',plane));

                figure;
                imagesc(HbO_roi,  [0, colorscale]); colormap(turbo);
                colorbar;
                title(sprintf('HbO content in frame %d',plane));
            end
        end

        if UnmixROI
            %Define directory for unmixing result
            unmix_dir = strcat(date_str,"-unmixed-images");
            if ~exist(unmix_dir,'dir')
                mkdir(unmix_dir);
            end
            cd(unmix_dir);
            % 
            % if Phantom
            %     fig = figure; 
            %     imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,plane)).*ROI; 
            %     colormap(gray);
            %     axis image
            %     saveas(fig,sprintf('US %d.png',plane));
            %     saveas(fig,sprintf('US %d.fig',plane));
            %     close(fig);
            % 
            %     fig = figure; 
            %     imshow(PAWidthAxis, PADepthAxis, collagen_roi*1000); 
            %     %colormap(gray);
            %     axis image
            %     saveas(fig,sprintf('Collagen %d.png',plane));
            %     saveas(fig,sprintf('Collagen %d.fig',plane));
            % end

            %Plot ultrasound
            fig = figure; 
            imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,plane)); colormap(gray);
            hold on
            plot_roi(gca,[Xi{plane} Yi{plane}]);
            hold off
            axis image
            colorbar eastoutside;
            title(strcat(s_ID,sprintf(' ultrasound frame %d',plane)));
            saveas(fig,sprintf('US %d.png',plane));
            saveas(fig,sprintf('US %d.fig',plane));
            if p~=2; close(fig); end

            %Plot photoacoustic
            for w = 1:length(W)

                PA_frame = reshape(M(:,w,p),[samples lines]);
                %Display PA frames too
                fig = figure; 
                alpha = PA_frame/max(M,[],'all');
                imagesc(PAWidthAxis, PADepthAxis, 20*log10(alpha), [-45 0]); colormap(hot);
                axis image
                colorbar southoutside;
                hold on
                plot_roi(gca,[Xi{plane} Yi{plane}]);
                hold off

                title(strcat(s_ID,sprintf(' %dnm PA frame %d',W(w),plane)));
                saveas(fig,sprintf('%dnm PA %d.png',W(w),plane));
                saveas(fig,sprintf('%dnm PA %d.fig',W(w),plane));
                if p~=2; close(fig); end
            end
            
            %Plot umixed concentrations
            if Collagen
                fig = figure; clf;
                %set(gcf,'Units','Normalized','Position',[0.2, 0.25, 0.7, 0.5]);
                imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,plane)); colormap(gray);
                colormap gray; axis image;
%                 hold on
%                 plot_roi(gca,[Xi{plane} Yi{plane}]);
%                 hold off
%                 xlabel('Lateral (mm)');
%                 ylabel('Axial (mm)');
                title(strcat(s_ID,sprintf(' collagen frame %d',plane)));
                colorbar('Location','southoutside','Visible','off');
                colorscale = 1;
                fig;
                new_ax = axes;
                c_max = max(collagen_roi,[],'all');
                alpha = ROI*0.3;
                % imagesc(new_ax, PAWidthAxis, PADepthAxis, 20*log(alpha),...
                %     'AlphaData',alpha>0, [-100 0]); 
                imagesc(new_ax, PAWidthAxis, PADepthAxis, collagen_roi*1000,...
                     'AlphaData',alpha, [0 colorscale]); 
                axis(new_ax,'image');
                new_ax.Visible = false;
                colormap(new_ax,'spring');
                colorbar('Location','southoutside')
%                 title(new_ax,'');
%                 xlabel(new_ax,'');
%                 ylabel(new_ax,'');
                hold on
                plot_roi(new_ax,[Xi{plane} Yi{plane}]);
                hold off
                saveas(fig,sprintf('Collagen %d.png',plane));
                saveas(fig,sprintf('Collagen %d.fig',plane));
                if p~=2; close(fig); end
                %{
                figure;
                imagesc(collagen_roi, [0, colorscale]); colormap(turbo);
                colorbar;
                title(sprintf('Collagen content in frame %d',plane));
                %}

            end
            
            if Water
                fig = figure; clf;
                %set(gcf,'Units','Normalized','Position',[0.2, 0.25, 0.7, 0.5]);
                imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,plane)); colormap(gray);
                colormap gray; axis image;
%                 hold on
%                 plot_roi(gca,[Xi{plane} Yi{plane}]);
%                 hold off
%                 xlabel('Lateral (mm)');
%                 ylabel('Axial (mm)');
                title(strcat(s_ID,sprintf(' water frame %d',plane)));
                colorbar('Location','southoutside','Visible','off');
                colorscale = 1;
                fig;
                new_ax = axes;
                alpha = water_roi/c_max;
                imagesc(new_ax, PAWidthAxis, PADepthAxis, 20*log(alpha),...
                    'AlphaData',alpha>0, [-100 0]); 
                axis(new_ax,'image');
                hold on
                plot_roi(new_ax,[Xi{plane} Yi{plane}]);
                hold off
                new_ax.Visible = false;
                colormap(new_ax,'parula');
                colorbar('Location','southoutside')
                saveas(fig,sprintf('Water %d.png',plane));
                saveas(fig,sprintf('Water %d.fig',plane));
                if p~=2; close(fig); end
                %{
                figure;
                imagesc(water_roi,  [0, colorscale]); colormap(turbo);
                colorbar;
                title(sprintf('Water content in frame %d',plane));
                %}
            end

            if Blood 
                fig = figure; clf;
                %set(gcf,'Units','Normalized','Position',[0.2, 0.25, 0.7, 0.5]);
                imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,plane)); colormap(gray);
                colormap gray; axis image;
%                 hold on
%                 plot_roi(gca,[Xi{plane} Yi{plane}]);
%                 hold off
%                 xlabel('Lateral (mm)');
%                 ylabel('Axial (mm)');
                title(strcat(s_ID,sprintf(' oxyhemoglobin frame %d',plane)));
                colorbar('Location','southoutside','Visible','off');
                colorscale = 50;
                fig;
                new_ax = axes;
                alpha = ROI*0.3;
                % imagesc(new_ax, PAWidthAxis, PADepthAxis, 20*log(alpha),...
                %     'AlphaData',alpha>0, [-100 0]); 
                imagesc(new_ax, PAWidthAxis, PADepthAxis, HbO_roi*1000,...
                     'AlphaData',alpha, [0 colorscale]); 
                axis(new_ax,'image');
                new_ax.Visible = false;
                colormap(new_ax,'parula');
                colorbar('Location','southoutside')
                hold on
                plot_roi(new_ax,[Xi{plane} Yi{plane}]);
                hold off
                saveas(fig,sprintf('HbO2 %d.png',plane));
                saveas(fig,sprintf('HbO2 %d.fig',plane));
                if p~=2; close(fig); end

                fig = figure; clf;
                %set(gcf,'Units','Normalized','Position',[0.2, 0.25, 0.7, 0.5]);
                imagesc(PAWidthAxis, PADepthAxis, US_small(:,:,plane)); colormap(gray);
                colormap gray; axis image;
%                 hold on
%                 plot_roi(gca,[Xi{plane} Yi{plane}]);
%                 hold off
%                 xlabel('Lateral (mm)');
%                 ylabel('Axial (mm)');
                title(strcat(s_ID,sprintf(' deoxyhemoglobin frame %d',plane)));
                colorbar('Location','southoutside','Visible','off');
                fig;
                new_ax = axes;
                %alpha = Hb_roi/c_max;
                % imagesc(new_ax, PAWidthAxis, PADepthAxis, 20*log(alpha),...
                %     'AlphaData',alpha>0, [-100 0]); 
                imagesc(new_ax, PAWidthAxis, PADepthAxis, Hb_roi*1000,...
                     'AlphaData',alpha, [0 colorscale]); 
                axis(new_ax,'image');
                new_ax.Visible = false;
                colormap(new_ax,'parula');
                colorbar('Location','southoutside')
                hold on
                plot_roi(new_ax,[Xi{plane} Yi{plane}]);
                hold off
                saveas(fig,sprintf('Hb %d.png',plane));
                saveas(fig,sprintf('Hb %d.fig',plane));
                if p~=2; close(fig); end
            end

            cd(study_dir);
        end
        
        unmix_collagen(:,:,p) = collagen_conc*1000;        
        %}
    end

    %Save ROI data for later
    if ROIchange
       save([fname,'_ROI.mat'],'ROIs','Xi','Yi'); 
    end

    if NROIchange
       save([fname,'_Noise.mat'],'NROIs','NXi','NYi','-v7.3'); 
    end

    %Save collagen data
    save(strcat(date_str,'_collagen_3D.mat'),'unmix_collagen');
    
    %% Same Sample Anatomical Comparison
    
    if ReproCollagen
        %cd(sample_dir);
        fig = figure;
        plot(P(s,:),tot_collagen,'-k+');
        title(['Total collagen content across repro tract ',s_ID]);
        saveas(fig,'Total collagen.png');
        saveas(fig,'Total collagen.fig');
        %close(fig)

        fig = figure;
        plot(P(s,:),avg_collagen,'-k+');
        title(['Average collagen content across repro tract ',s_ID]);
        saveas(fig,'Avg collagen.png');
        saveas(fig,'Avg collagen.fig');
        %close(fig)
    end
    
    %Log in study matrix
    LR_tot(s,:) = tot_collagen;
    LR_avg(s,:) = avg_collagen;
    O2_avg(s,:) = avg_O2;

    if Blood & Collagen & Water
        LR_tot_all(s,:,1) = tot_collagen;
        LR_avg_all(s,:,1) = avg_collagen; 
        LR_tot_all(s,:,2) = tot_water;
        LR_avg_all(s,:,2) = avg_water; 
        LR_tot_all(s,:,3) = tot_Hb;
        LR_avg_all(s,:,3) = avg_Hb; 
        LR_tot_all(s,:,4) = tot_HbO;
        LR_avg_all(s,:,4) = avg_HbO; 
    end

    %Save mask data
    if Mask
        mask_dir = strcat(study_dir);
        cd(mask_dir);
        save([s_ID,'_Mask.mat'],'im_masks');
    end
end

%% Cross Sample Comparison
%Plot collagen bar graphs across repro tract
%Total collagen
%X = categorical({'Vagina','Vaginal Cervix','Uterine Cervix','Uterus'});
%X = reordercats(X,{'Vagina','Vaginal Cervix','Uterine Cervix','Uterus'});


collagen_dir = strcat(project_dir,"\Results\Collagen");
cd(collagen_dir);
save(strcat('collagen_unmix',date_str,'.mat'),'LR_avg','LR_tot','P');

X = {'Vagina','ExternalOs','InternalOs','Uterus'};
L = {'Normal','Prolapsed'};

%ANOVA 
%[p_a,tbl_a,stats_a] = anova2(LR_avg,hets);
%c_a = multcompare(stats_a)


for s = 1:studies            
    for p = 1:planes
        i = (s-1)*planes + p;
        study_split = split(S(s),'\');
        this_id = convertCharsToStrings(study_split{end});
        ID = [ID; this_id];
        if s <= hets
            Type(i,1) = 'Normal';
        else
            Type(i,1) = 'Prolapsed';
        end
        
        switch p
            
            case 1
                Organ(i,1) = {'Vagina'};
            case 2
                Organ(i,1) = {'ExternalOs'};
            case 3
                Organ(i,1) = {'InternalOs'};
            case 4
                Organ(i,1) = {'Uterus'};
        end
        
        Concentration(i,1) = LR_avg(s,p);
        Quantity(i,1) = LR_tot(s,p);
        if Blood
            Oxygenation(i,1) = O2_avg(s,p);
        end
    end
end


if Blood
    tblout = table(ID,Type,Organ,Concentration,Oxygenation);
else
    tblout = table(ID,Type,Organ,Concentration);
end

%Write table to results folder
for w = W
    date_str = strcat(date_str,'-',num2str(w));
end
af = strcat(date_str,'-uspa.csv');
cd('D:\Andrew Publications\Photoacoustics 2025\Results\Collagen')
writetable(tblout,af);

%Read in table for analysis
%af = "2025-07-09-cb-range-normal-uspa.csv"
tblin = readtable(af);     
tblin.Organ = categorical(tblin.Organ,X);
tblin.Type = categorical(tblin.Type,L);

figure;
boxchart(tblin.Organ,tblin.Concentration*1000,'GroupByColor',tblin.Type);
legend(L,'Location','northeast');
ylabel(sprintf('PA Spectral Unmixing\nCollagen Concentration (mM)'));  

figure;
boxchart(tblin.Organ,tblin.Oxygenation*1000,'GroupByColor',tblin.Type);
legend(L,'Location','northeast');
ylabel(sprintf('PA Spectral Unmixing\nCollagen Quantity (mM)'));   



