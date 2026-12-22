function [MeshX, MeshY] = computeMeshGrids(X,Y);
% This function creates data mesh. While X, Y matrices contain centers of
% the measurement points, MeshX, MeshY define boxes encapsulating said
% points.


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

% Plot figure to visualy check if MeshX and MeshY were computed correctly
figure(); mesh(MeshX,MeshY,ones(size(MeshX))); view([0 90]); hold on;
scatter3(X(:), Y(:), ones(numel(X),1), 1,'xr'); axis equal;
% Check if all points


end