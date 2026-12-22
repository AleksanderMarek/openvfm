clear all; clc; close all;

% This script loads displacement data obtained using DIC and computes
% deformation fields (strains, rotations, deformation gradient)

% Load displacement data
inp_file = 'DN_45_3_displacement_data';
load(inp_file);

% Temporal smoothing data (sgolay filter)
temporal_smoothing = 1; %0/1 switch off/on
temporal_window = 11;% Set temporal smoothing window
temporal_order = 3; %Order of polynomial

% Spatial smoothing data (Gaussian filter)
spatial_smoothing = 1; %0/1 switch off/on
filtSigma = 2; %Magnitude of smoothing
window_size = floor(filtSigma*6); %Window of smoothing (fixed to 6*filtSigma)
imageFilter = fspecial('gaussian', window_size, filtSigma); %Create filter

% Define angle (in degrees) for material orientation (between horizontal axis and
% rolling direction
ang = 45;

% Thickness of specimen [mm]
thickness = 1.5;

% Trim data in time
framelist = [90:10:200, 220:20:360, 370:10:530]; % DN 45_3
% framelist = 1:50;

% Define how to trim data to remove edges effects
Xdata = 2:size(X,2)-2;
Ydata = 2:size(X,1)-2;

% Plot Force vs displacement with selected data points
figure(); plot(time.time(1:length(FGlob)), FGlob, '-k', 'linewidth', 2); hold on; scatter(time.time(framelist), FGlob(framelist), 'xr', 'linewidth', 2);
xlabel('Displacement of the bottom edge of ROI [mm]'); ylabel('Force [N]');
xlim([0 max(time.time)]); ylim([0 max(FGlob)]); grid on;
legend({'All data', 'Data selected for identification'});
% Plot Force vs frame with selected data points
% figure(); plot(FGlob, '-k', 'linewidth', 2); hold on; scatter(framelist, FGlob(framelist), 'xr', 'linewidth', 2);
%% Make sure all data points have X and Y coordinate

if all(~isnan(X(:)) == ~isnan(Y(:)))
   fprintf('All points have both X and Y coordinate... PASSED\n'); 
end

%% Check which points contain data

indexlist = find(~isnan(X(:)));

%% Create MeshX, MeshY for calculating surface of each point and region span

[MeshX, MeshY] = computeMeshGrids(X,Y);

%% Temporal smoothing
if temporal_smoothing; %if temporal smoothing is to be performed
    wb = waitbar(0, 'Temporal Smoothing');
    for ii = 1:numel(Ux(:,:,1)); %loop over all data points
        waitbar(ii/numel(Ux(:,:,1))); %Show progress
        [kk, ll] = ind2sub([size(Ux,1), size(Ux,2)], ii); % get subscripts from linear indices
        if ~all(isnan(Ux(kk,ll,:))) || ~all(isnan(Uy(kk,ll,:))) %if both displacements are non-NaN
            Ux(kk, ll, :) = smooth(time.time, Ux(kk, ll, :), temporal_window, 'sgolay', temporal_order); %Smooth Ux
            Uy(kk, ll, :) = smooth(time.time, Uy(kk, ll, :), temporal_window, 'sgolay', temporal_order); %Smooth Uy
        end
    end
    close(wb);
    fprintf('Temporal smoothing finished!\n');
end

% trim data in time
Ux = Ux(:,:,framelist);
Uy = Uy(:,:,framelist);
FGlob = FGlob(framelist);

Ux_smooth = Ux;
Uy_smooth = Uy;

%% Spatial smoothing and strain calculations
wb = waitbar(0, 'Calculating strains'); %Show progress
for t = 1:size(Ux,3); %loop over all frames
    if spatial_smoothing; %if spatial smoothing is to be performed
        Ux_smooth(:,:,t) = nanconv(Ux(:,:,t), imageFilter, 'edge', 'nanout');
        Uy_smooth(:,:,t) = nanconv(Uy(:,:,t), imageFilter, 'edge', 'nanout');
    end
    
    if t == 1 %initialize deformation
        [deformation] = deformationGradient(Ux_smooth(:,:,t),Uy_smooth(:,:,t),X,Y, indexlist, ang);
    else % Calculate deformation and merge with the main structure
        deformation_curr = deformationGradient(Ux_smooth(:,:,t),Uy_smooth(:,:,t),X,Y, indexlist, ang);
        deformation = mergeDeformationFrames(deformation,deformation_curr);
    end
    waitbar(t/size(Ux,3));
end
     close(wb);   


%% Area matrix

diffX = diff(MeshX,1,2); diffX = diffX(1:end-1,:);
diffY = diff(MeshY,1,1); diffY = diffY(:,1:end-1);
area = abs(diffX).*abs(diffY);
area = area*thickness;


%% Trim data

[X,Y,area,deformation,MeshX,MeshY,Ux,Uy] = trimKinematicData(X,Y,area,deformation,MeshX,MeshY,Xdata,Ydata,Ux,Uy);

if all(~isnan(area(~isnan(X))));
    fprintf('Area value for all data points... PASSED\n')
else
    fprintf('Area value for all data points... FAILED\n')
end

% Plot figure to visualy check if MeshX and MeshY were computed correctly
figure(); mesh(MeshX,MeshY,ones(size(MeshX))); view([0 90]); hold on;
scatter3(X(:), Y(:), ones(numel(X),1), 1,'xr'); axis equal;

%% dataInfo 

dataInfo.dispName = inp_file;
dataInfo.frames = framelist;
dataInfo.smoothing.temporal_smoothing = temporal_smoothing;
dataInfo.smoothing.temporal_window = temporal_window;% Set temporal smoothing window
dataInfo.smoothing.temporal_order = temporal_order; %Order of polynomial
dataInfo.smoothing.spatial_smoothing = spatial_smoothing; %0/1 switch off/on
dataInfo.smoothing.filtSigma = filtSigma; %Magnitude of smoothing
dataInfo.trim.Xdata = Xdata;
dataInfo.trim.Ydata = Ydata;
dataInfo.angle = ang;

dataInfo.disp.Ux = Ux;
dataInfo.disp.Uy = Uy;

dataInfo.X = X;
dataInfo.Y = Y;
indexlist = find(~isnan(X(:)));
dataInfo.indexlist = indexlist;
%% Time

time.time = time.time(framelist);
if length(time.time)>1;
    time.dt = [0, diff(time.time)];
else
    time.dt = [time.time];
end
[deformation] = convertDataFromFlat(deformation, area, indexlist);

DNClipOfKinematicFields(X,Y,Ux,Uy,deformation,dataInfo,FGlob, time,'Clips_of_deformation_vonMises_linear')
save('DN_45_3_deformation_data',...
    'FGlob', 'time', 'deformation', 'area', 'dataInfo');