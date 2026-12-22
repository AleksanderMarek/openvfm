function [meshData] = generateVirtualMesh(X, Y, nElem, BC_settings, options, Ux)
% generateVirtualMesh this function generates a virtual mesh used in the VFM for 
%                     implementing the sensitivity-based virtual fields
%   Inputs:
%       X - Array [nPointsY x nPointsX] of X coordinates of all data points
%           in the ROI; Notches, holes etc. are represented with NaNs
%       Y - Array [nPointsY x nPointsX] of Y coordinates of all data points
%           in the ROI; Notches, holes etc. are represented with NaNs
%       nElem - Vector [1 x 2] corresponding to the number of virtual
%           elements in x and y directions
%       BC_settings - Matrix [2 x 4] defining boundary conditions on the
%           edges of ROI. Each column correspond to one edge:             
%                   _________________
%                   |        1      |
%                   |               |
%                   | 2           4 |
%                   |               |
%                   |_______3_______|
% 
%           1st row corresponds to the constraints on X direction
%           2nd row corresponds to the constraints on Y direction
%           3 types of constraints are available:
%               -   0 - no constraint
%               -   1 - displacements fixed along the edge
%               -   2 - displacements constant along the edge
%           Mind that boundary conditions at adjacent edges cannot exclude
%           each other
%
%       options - structure:
%             fields:
%                   nlgeom (0/1) - large deformation on/off 
%                                   If 1 1st Piola-Kirchhoff stress tensor
%                                   is assumed for VFs
%       Ux - Array [nPointsY x nPointsX x 1] with position/displacement/strains
%           just to check for notches (NaNs). If the X,Y matrices contain
%           NaN in the cut-outs, they can be passed as this argument.
%
% See also sensitivityVFs


% Establish which points are data points (non-NaN)
indexlist = find(isnan(Ux(:,:,1))==0);

% Number of data points
nMeasPt = length(indexlist);

% Number of desired virtual elements
nXelem = nElem(1);
nYelem = nElem(2);
totalElems = nXelem*nYelem;

% Check that Y coordinates are decreasing along columns
deltaY = diff(Y,1,1);
avg_pitchY = mean(reshape(deltaY, numel(deltaY), 1), 'omitnan');
if avg_pitchY>0
    YDownDecreaseFlag = 0;
else
    YDownDecreaseFlag = 1;
end

% Construct data elements coordinates
[meshElemsX, meshElemsY] = computeMeshGrids(X,Y);

%If YDownDecreaseFlag == 0, flip data elements coordinates
if YDownDecreaseFlag

else
    meshElemsX = flipud(meshElemsX);
    meshElemsY = flipud(meshElemsY);
end
    
% Plot a figure to visualy check if MeshX and MeshY were computed correctly
figure(); ax1 = axes(); data_elem_mesh = mesh(meshElemsX,meshElemsY,ones(size(meshElemsX))); view([0 90]); hold on;
data_scatter = scatter3(X(:), Y(:), ones(numel(X),1), 1,'xr'); axis equal;


% Find nodes to build virtual mesh upon
[Xvirtvec, Yvirtvec] = seedVirtualNodes(nElem, meshElemsX, meshElemsY, YDownDecreaseFlag); 

% Build a virtual mesh
[vXcoords, vYcoords] = meshgrid(Xvirtvec, Yvirtvec);
if size(vXcoords) ~= [nYelem+1, nXelem+1];
    disp('Size of virtual mesh is not valid')
end

virt_elem_mesh = mesh(ax1, vXcoords,vYcoords,ones(size(vXcoords)), 'FaceColor', 'none', 'EdgeColor', 'k');
legend([data_scatter, data_elem_mesh, virt_elem_mesh], {'Data points', 'Data elements', 'virtual elements'}, 'Location', 'Best');

% Define numeration of the virtual nodes
vCoordsGrid = reshape(1:numel(vXcoords), size(vXcoords));

% Assembly connectivity matrix (assigning node numbers to each element)
virtConnectivity = zeros(4, totalElems);
for el_row = 1:nYelem
    for el_col = 1:nXelem
        num_elem = (el_row-1)*nXelem+el_col;
        if YDownDecreaseFlag
            virtConnectivity(:,num_elem) = [vCoordsGrid(el_row, el_col);
                                            vCoordsGrid(el_row+1, el_col);
                                            vCoordsGrid(el_row+1, el_col+1);
                                            vCoordsGrid(el_row, el_col+1)];
        else
            virtConnectivity(:,num_elem) = [vCoordsGrid(el_row+1, el_col);
                                            vCoordsGrid(el_row, el_col);
                                            vCoordsGrid(el_row, el_col+1);
                                            vCoordsGrid(el_row+1, el_col+1)];
        end
    end
end

% Total number of virtual nodes
nVirtNodes = numel(vXcoords);

% Total number of virtual DoFs
nDofs = 2*nVirtNodes;

% Associate virtual elements with data points
nElem = zeros(nMeasPt,1); %matrix assigning for each point the virtual element it is contained by
for elem = 1:totalElems %loop over every virtual element and find associated data points
%     Fetch element's coordinates
    Xcoords_el = vXcoords(virtConnectivity(:,elem));
    Ycoords_el = vYcoords(virtConnectivity(:,elem));
%     Find all data points within this element
    [in_elem] = inpolygon(X(indexlist), Y(indexlist), Xcoords_el, Ycoords_el);
    nElem(in_elem == 1) = elem;
end
if any(nElem==0)
    disp('WARNING: Some data points are not associated with any virtual element')
end

% Assembly Global Strain-Displacement Matrix (Bglob*vU = eps);
% First nMeasPt rows in A correspond to c11 strains, next nMeasPt to c22
% strains, third nMeasPt to c12, fourth to c21
if options.nlgeom 
    Bglob = zeros(4*nMeasPt, nDofs);
else
    Bglob = zeros(3*nMeasPt, nDofs);
end
NGlob = zeros(nMeasPt, nVirtNodes); % preallocation for global shape matrix

% Loop over every data point and compute virtual strain-displacement matrix
% Assembly all contributions in one global virtual strain-displ matrix
for pt = 1:nMeasPt;
%     Retrieve DoFs of the element assocaited with given data points
    ptDofs = [2*virtConnectivity(:,nElem(pt))-1, 2*virtConnectivity(:,nElem(pt))]';
    ptDofs = reshape(ptDofs,8,1);
%     Retrieve coordinates of this point
    ptCoords = [X(indexlist(pt)), Y(indexlist(pt))];
%     Calculate strain-displacement matrix for this element evaluated at
%     coordinates of the data point
    [B,N] = calcStrainDisplMat(ptCoords, nElem(pt), virtConnectivity,...
         vXcoords, vYcoords, vCoordsGrid, options);    
     Bglob(pt, ptDofs) = B(1,:);
     Bglob(pt+nMeasPt, ptDofs) = B(2,:);
     Bglob(pt+2*nMeasPt, ptDofs) = B(3,:);
     if options.nlgeom
         Bglob(pt+3*nMeasPt, ptDofs) = B(4,:);
     end
     NGlob(pt, virtConnectivity(:,nElem(pt))) = N;  
end


% Impose virtual boundary conditions
[Bbar, actDofs] = setBCs(Bglob, BC_settings, vCoordsGrid);

% Calculate pseudo-inverse of modified global strain-displacement matrix
Binv = pinv(Bbar);


% Store virtual mesh characteristics in meshData structture
meshData.Bglob = sparse(Bglob);
meshData.Binv = sparse(Binv);
meshData.actDofs = actDofs;
meshData.vXcoords = vXcoords;
meshData.vYcoords = vYcoords;
meshData.virtConnectivity = virtConnectivity;
meshData.vCoordsGrid = vCoordsGrid;
meshData.BC_settings = BC_settings;
meshData.indexlist = indexlist;
meshData.NGlob = sparse(NGlob);
meshData.YDownDecreaseFlag = YDownDecreaseFlag;


end

function [Xvec, Yvec] = seedVirtualNodes(nElem, meshElemsX, meshElemsY, YDownDecreaseFlag);

    % Calculate approximate positions of the nodes so that elements are
    % equi-sized

    ptPosX = sort(unique(meshElemsX(~isnan(meshElemsX))),'ascend');
    if YDownDecreaseFlag
        ptPosY = sort(unique(meshElemsY(~isnan(meshElemsY))),'descend');
    else
        ptPosY = sort(unique(meshElemsY(~isnan(meshElemsY))),'ascend');
    end
    
    Xvec = linspace(ptPosX(1), ptPosX(end), nElem(1)+1);
    Yvec = linspace(ptPosY(1), ptPosY(end), nElem(2)+1);

    % Readjust the nodes so that they do not lie within a data element

    % X direction
    for ii = 2:length(Xvec)-1;
        tmp = abs(ptPosX(2:end-1)-Xvec(ii));
        [~, idx] = min(tmp);
        Xvec(ii) = ptPosX(idx+1);
    end

    % Y direction
    for ii = 2:length(Yvec)-1
        tmp = abs(ptPosY(2:end-1)-Yvec(ii));
        [~, idx] = min(tmp);
        Yvec(ii) = ptPosY(idx+1);
    end

end

function [Bbar, actDofs] = setBCs(Bglob, settings, vCoordsGrid);
%   Modify global strain-displacement matrix to account for boundary
%   conditions
    Bbar = Bglob;
    BCfixed = [];
    BCslaves = [];
    BCmasters = [];
    for edge = 1:4
%         Get DoFs of the edge
        if edge == 1;
            edgeDofsX = vCoordsGrid(1,:)*2-1;
            edgeDofsY = edgeDofsX + 1;
            masterDofs = [2*vCoordsGrid(1,1)-1, 2*vCoordsGrid(1,1)];
            slaveDofs = [edgeDofsX(2:end); edgeDofsY(2:end)];
        elseif edge == 2;
            edgeDofsX = transpose(vCoordsGrid(:,1)*2-1);
            edgeDofsY = edgeDofsX + 1;
            masterDofs = [2*vCoordsGrid(1,1)-1, 2*vCoordsGrid(1,1)];
            slaveDofs = [edgeDofsX(2:end); edgeDofsY(2:end)];
        elseif edge == 3;
            edgeDofsX = vCoordsGrid(end,:)*2-1;
            edgeDofsY = edgeDofsX + 1;
            masterDofs = [2*vCoordsGrid(end,end)-1, 2*vCoordsGrid(end,end)];
            slaveDofs = [edgeDofsX(1:end-1); edgeDofsY(1:end-1)];
        elseif edge == 4
            edgeDofsX = transpose(vCoordsGrid(:,end)*2-1);
            edgeDofsY = edgeDofsX+1;
            masterDofs = [2*vCoordsGrid(end,end)-1, 2*vCoordsGrid(end,end)];
            slaveDofs = [edgeDofsX(1:end-1); edgeDofsY(1:end-1)];
        end
        % Set x-direction
        if settings(1,edge) == 0 %if no constraint
        elseif settings(1,edge) == 1 %if edge is fixed
            BCfixed = [BCfixed, edgeDofsX];
        elseif settings(2,edge) == 2 %if edge is constant
            Bbar(:, masterDofs(1)) = Bbar(:, masterDofs(1))+sum(Bbar(:, slaveDofs(1,:)),2);
            BCslaves = [BCslaves, slaveDofs(1,:)];
            BCmasters = [BCmasters, masterDofs(1)];
        end
        % Set y-direction
        if settings(2,edge) == 0 %if no constraint
        elseif settings(2,edge) == 1 %if edge is fixed
            BCfixed = [BCfixed, edgeDofsY];
        elseif settings(2,edge) == 2 %if edge is constant
            Bbar(:, masterDofs(2)) = Bbar(:, masterDofs(2))+sum(Bbar(:, slaveDofs(2,:)),2);
            BCslaves = [BCslaves, slaveDofs(2,:)];
            BCmasters = [BCmasters, masterDofs(2)];
        end
    end
%     Check for conflict between fixed and master nodes
    conflict = intersect(BCmasters, BCfixed);
    if ~isempty(conflict)
        error('Incompatible Boundary Conditions, adjacent boundary conditions cannot be both fixed/uniform')
    end
%     Remove redundant BCs
    Bbar(:,[BCfixed,BCslaves]) = [];
    actDofs = 1:2*numel(vCoordsGrid);
    actDofs([BCslaves,BCfixed]) = [];
    
end

function [B,N] = calcStrainDisplMat(ptCoords, elemNum, connectivity, vXcoords,...
    vYcoords, vCoordsGrid, options)
% Calculates strain-displacement matrix at a point within an element

    % Preallocate memory of active DoFs
    dofs = zeros(8,1);
    dofs(1:2:7) = 2*(connectivity(:,elemNum))-ones(4,1); %dofs in x direction
    dofs(2:2:8) = 2*connectivity(:,elemNum); %dofs in y direction
    nodeCoords = zeros(4,2); %preallocate memory for coordinates of nodes of active element
    for i = 1:4 %loop over 4 nodes
        %find indices corresponding to active node in the grid
        [node(1), node(2)] = find(connectivity(i,elemNum)==vCoordsGrid); 
       %locate x coordinate of this node
       nodeCoords(i,1) = vXcoords(node(1), node(2));
       %locate y coordinate of this node
       nodeCoords(i,2) = vYcoords(node(1), node(2));
    end
    % Inverse transformation to obtain local coordinates of measurement point
    % within the element
    [xi, eta] = inverseTransform(nodeCoords, ptCoords);
    % Calculate Jacobian
    [N, dNdxi] = shapeFunctions(xi,eta);
    J = dNdxi'*nodeCoords;
    %derivatives of shape function wrt global coordinate system
    dNdx = dNdxi/J;
    %assemble the strain matrix
    B = strainMatrix(dNdx, options);
end

function [xi, eta] = inverseTransform(nodeCoords, ptCoords);
    %%Documentation
    % This function transforms global coordinates within isoparametric
    % quadrilateral element into local ones
    % Input:
    % nodeCords - [4x2] matrix containing coordinates of element nodes in
    % global reference frame
    % ptCoords - global coordinates of point of interest
    % Based on Chongyu Hua, An inverse transformation for quadrilateral
    % isoparametric elements: Analysis and application, Finite Elements in
    % Analysis and Design, vol 7, 1990

    % Node ordering is of type (d) in the article
    %%Function
    A = [-1 1 -1 1; -1 -1 1 1; 1 -1 -1 1]*nodeCoords; %eq (12)
    d = [4*ptCoords(1)-(sum(nodeCoords(:,1))); 4*ptCoords(2)-(sum(nodeCoords(:,2)))]; %eq (8)

    d1 = d(1); d2=d(2);
    a1 = A(1,1); a2 = A(1,2); b1 = A(2,1); b2 = A(2,2); c1 = A(3,1); c2 = A(3,2);
    % Parameters from table 1
    ab = a1*b2-a2*b1; ac = a1*c2-a2*c1; ad = a1*d2-a2*d1; cb = c1*b2-c2*b1;
    da = d1*a2-d2*a1; dc = d1*c2-d2*c1; ba = b1*a2-b2*a1; db = d1*b2-d2*b1;
    bd = b1*d2-b2*d1; bc = b1*c2-b2*c1;

    % Algorithms from table 1
    if a1*a2*ab*ac ~= 0 || (a1==0 && a2*c1 ~= 0) || (a2 == 0 && a1*b2 ~= 0)
        xi = roots([ab, cb+da, dc]);
        xi = xi(abs(xi)<1);
        eta = (ad+ba*xi)/ac;
    elseif a1*a2 ~= 0 && ab == 0
        xi = (a1*dc)/(b1*ac+a1*ad);
        eta = ad/ac;
    elseif a1*a2 ~= 0 && ac == 0
        xi = ad/ab;
        eta = (a1*db)/(c1*ab+a1*ad);
    else
        xi = dc/(a1*d2+bc);
        eta = bd/(a2*d1+bc);
    end
end

function [N, dNdxi] = shapeFunctions(xi, eta);
    %% Documentation
    % This function returns matrix containing shape functions and matrix contaning
    % derivative of shape functions with respect to local coord system for 4-noded
    % quadrilateral element calculated at local coordinates xi, eta

    %% Function

    % Shape functions
    N = zeros(1,4);
    N(1) = 0.25*(1-xi)*(1+eta);
    N(2) = 0.25*(1-xi)*(1-eta);
    N(3) = 0.25*(1+xi)*(1-eta);
    N(4) = 0.25*(1+xi)*(1+eta);

    dNdxi = zeros(4,2);
    dNdxi(1,1) = -0.25*(1+eta);
    dNdxi(1,2) = 0.25*(1-xi);
    dNdxi(2,1) = -0.25*(1-eta);
    dNdxi(2,2) = -0.25*(1-xi);
    dNdxi(3,1) = 0.25*(1-eta);
    dNdxi(3,2) = -0.25*(1+xi);
    dNdxi(4,1) = 0.25*(1+eta);
    dNdxi(4,2) = 0.25*(1+xi);


end %function

function B = strainMatrix(dNdx, options);
    %% Documentation
    % This function assembles element strain-displacement matrix for 4-noded quadrilateral
    % element given derivatives of shape functions with respect to global
    % coordinate system

    %% Function

    if options.nlgeom == 1;
        B = [dNdx(1,1), 0, dNdx(2,1), 0, dNdx(3,1), 0, dNdx(4,1), 0;
            0, dNdx(1,2), 0, dNdx(2,2), 0, dNdx(3,2), 0, dNdx(4,2);
            dNdx(1,2), 0, dNdx(2,2), 0, dNdx(3,2), 0, dNdx(4,2), 0;
            0, dNdx(1,1), 0, dNdx(2,1), 0, dNdx(3,1), 0, dNdx(4,1)];
    else
        B = [dNdx(1,1), 0, dNdx(2,1), 0, dNdx(3,1), 0, dNdx(4,1), 0;
            0, dNdx(1,2), 0, dNdx(2,2), 0, dNdx(3,2), 0, dNdx(4,2);
            dNdx(1,2), dNdx(1,1), dNdx(2,2), dNdx(2,1), dNdx(3,2), dNdx(3,1), ...
            dNdx(4,2), dNdx(4,1)];
    end

end %function

function [MeshX, MeshY] = computeMeshGrids(X,Y);
% This function generate mesh of data points. Instead of representing an
% area of DIC measurement as a point in the middle, the corners of such
% area are found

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


% Check if all points


end