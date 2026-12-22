function VF = ManualVFs(testProp, type, options, FGlob);
%% Documentation
%This function produces maps of virtual fields based on the work of [1]
% Inputs:
% -strain - structure containing strain history for each point
% -coords - coordinate matrix for each point of measurement
% -type - vector of booleans to define generated VFs
% -angle - angle between global coordinate system and material coordinate
% system (angle = 0 for isotropic plasticity)
% -region - bounding coordinates of region of interest

%% TYPES OF SUPPORTED VFs
% -Type 1 - Uniform virtual fields - constant c22 strain equal to '1/H',
% other components equal to 0. Reaction force has to be included on both
% boundaries hence u_top = 2
%       u_1 = 0; u_2 = y/H;
%       eps_11 = 0; eps_22 = 1/H; eps_12 = 0;
% -Type 2 - This includes both shearing and horizontal stress and doesn't
% include vertical stress. As the displacement at the top boundary = 0 no EVW is included in cost function 
%   u_1 = x/W*(abs(y)-H)/H; u_2 = 0;
%   eps_11 = 1/W*(abs(y)-H)/H; eps_22 = 0; eps_12 = sgn(y)*x/WH
% -Type 3 - Periodical, includes all 3 components.
% As the displacement at the top boundary = 0 no EVW is included in cost function 
%   u_1 = u_2 = 1/pi*sin(pi*x/W)*cos(pi*y/2H)
%   eps_11 = 1/W cos(pi*x/W)*cos(pi*y/2H); eps_22 =
%   -1/2H*sin(pi*x/W)*sin(pi*y/2H); eps_12 = eps_11 + eps_22

% Outputs:
% - VF - structure containing virtual strains and displacements at the top
% boundary

% Reference:
% [1] - Rossi, M., Pierron, F., Stamborska, M.: Application of the virtual
% fields method to large strain anisotropic plasticity. IJSS, pp. 322-355
% (2016). DOI: 10.1016/j.ijsolstr.2016.07.015

% WRITTEN BY: Aleksander Marek (A.Marek@soton.ac.uk, aleksander.marek.pl@gmail.com)
% University of Southampton, September 2016

% Rotation Matrix 
% angle = angle*pi/180;
% c = cos(angle); s = sin(angle); Rcoef = eye(3,3); Rcoef(3,3) = 2; 
% Rmat = [c^2 s^2 2*s*c; s^2 c^2 -2*s*c; -s*c s*c c^2-s^2];
% Rmat(abs(Rmat)<eps) = 0;
% Rmat = Rcoef*Rmat*inv(Rcoef);

X = testProp.X;
Y = testProp.Y;

[MeshX, MeshY] = computeMeshGrids(X,Y);

region = [min(MeshX(:)) max(MeshX(:));
          min(MeshY(:)) max(MeshY(:))];
% region = [min(X(:)) max(X(:));
%           min(Y(:)) max(Y(:))];

W = abs(region(1,2)-region(1,1))/2; %Half-Width of ROI
H = abs(region(2,2)-region(2,1))/2; %Half-Height of ROI

% Shift coordinates so the center of ROI is (0,0)
X = X-(region(1,1)+region(1,2))/2;
Y = Y-(region(2,1)+region(2,2))/2;

% Define number of time steps
n_times = length(FGlob);

% Preallocate of memory
VF = struct();

% Loop over all possible VFs
for field = 1:length(type)
    if type(field) % If field is needed
       field_name = ['field',num2str(field)];
       VF.(field_name) = struct();
       VF.(field_name).eps = zeros(size(X,1), size(X,2), 4, n_times);
       VF.(field_name).u = zeros(n_times, 2, 4);
       switch field
           case 1
               VF.(field_name).eps(:,:,1,:) = repmat(zeros(size(X)), 1, 1, 1, n_times);
               VF.(field_name).eps(:,:,4,:) = repmat(1/H*ones(size(X)), 1, 1, 1, n_times);
               VF.(field_name).eps(:,:,2,:) = repmat(zeros(size(X)), 1, 1, 1, n_times);
               VF.(field_name).eps(:,:,3,:) = repmat(zeros(size(X)), 1, 1, 1, n_times);
               VF.(field_name).u(:,2,1) = 2*ones(size(FGlob));   
           case 2
               VF.(field_name).eps(:,:,1,:) = repmat((abs(Y)-H)/(H*W), 1, 1, 1, n_times);
               VF.(field_name).eps(:,:,4,:) = repmat(zeros(size(X)), 1, 1, 1, n_times);
               VF.(field_name).eps(:,:,2,:) = repmat(sign(Y).*X/(H*W), 1, 1, 1, n_times);
               VF.(field_name).eps(:,:,3,:) = repmat(zeros(size(X)), 1, 1, 1, n_times);
               VF.(field_name).u(:,2,1)  = zeros(size(FGlob));   
           case 3
               VF.(field_name).eps(:,:,1,:) = repmat(1/W*cos(pi*X/W).*cos(pi*Y/(2*H)), 1, 1, 1, n_times);
               VF.(field_name).eps(:,:,4,:) = repmat(-1/(2*H)*sin(pi*X/W).*sin(pi*Y/(2*H)), 1, 1, 1, n_times);
               VF.(field_name).eps(:,:,2,:) = VF.(field_name).eps(:,:,4,:);
               VF.(field_name).eps(:,:,3,:) = VF.(field_name).eps(:,:,1,:);
               VF.(field_name).u(:,2,1)  = zeros(size(FGlob));   
       end                      
    end
end

%If small deformation formulate, reduce to 3 components
if ~options.nlgeom
    for field = 1:length(type)
        if type(field) % If field is needed
            field_name = ['field',num2str(field)];
            VF.(field_name).eps(:,:,5,:) = VF.(field_name).eps(:,:,2,:)+VF.(field_name).eps(:,:,3,:);
            VF.(field_name).eps = VF.(field_name).eps(:,:,[1 4 5],:);
        end
    end
        
end


end
function [MeshX, MeshY] = computeMeshGrids(X,Y);
    % Preallcoate MeshX and compute average pitch in X direction
    MeshX = nan(size(X)+[1 1]);  deltaX = diff(X,1,2);
    avg_pitchX = mean(reshape(deltaX, numel(deltaX), 1), 'omitnan');
    % Preallcoate MeshX and compute average pitch in Y direction
    MeshY = nan(size(X)+[1 1]); deltaY = diff(Y,1,1);
    avg_pitchY = mean(reshape(deltaY, numel(deltaY), 1), 'omitnan');


    % Loop over interior of MeshX, MeshY and allocate corner coordinates
    for ii = 2:size(MeshX,1)-1;
        for jj = 2:size(MeshX,2)-1;
                if ii>1 && jj > 1 % Compute pitch at the point
                    pitchX = X(ii,jj)-X(ii,jj-1);
                    pitchY = Y(ii,jj)-Y(ii-1,jj);
                else %if can't compute use average
                    pitchX = avg_pitchX;
                    pitchY = avg_pitchY;
                end %If computed pitch is nan, use average
                if isnan(pitchX)
                    pitchX = avg_pitchX;
                end
                if isnan(pitchY)
                    pitchY = avg_pitchY;
                end
                % Compute coordinate of the corner based on left and right hand
                % side
                Xcoord = mean([X(ii-1,jj)-pitchX/2, X(ii-1,jj-1)+pitchX/2], 'omitnan');
                Ycoord = mean([Y(ii,jj-1)-pitchY/2, Y(ii-1,jj-1)+pitchY/2], 'omitnan');
                if ~isnan(Xcoord) % Allocate X-coordinate to left top and bottom corner
                    MeshX(ii-1,jj) = Xcoord; 
                    MeshX(ii,jj) = Xcoord;                
                end
                if ~isnan(Ycoord) % Allocate Y-coordinate to top left and right corner
                    MeshY(ii,jj-1) = Ycoord;
                    MeshY(ii,jj) = Ycoord;                
                end


        end
    end
    
    
%% Extrapolate remaining data points
% Find correct data points
valid = find(~isnan(MeshX) & ~isnan(MeshY));
% Create a list of missing points
nan_id = 1:numel(MeshX); nan_id(valid) = [];
[yind, xind] = ind2sub(size(MeshX), valid);
% Create interpolants
%MeshX
FintX = scatteredInterpolant(xind, yind, MeshX(valid), 'linear');
%MeshY
FintY = scatteredInterpolant(xind, yind, MeshY(valid), 'linear');

% indices for missing points 
[yind, xind] = ind2sub(size(MeshX), nan_id);
%Extrapolate unknown points
MeshX(nan_id) = FintX(xind, yind);
MeshY(nan_id) = FintY(xind, yind);

end
