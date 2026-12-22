function [VF, VU] = sensitivityVFs(refmap, meshData, options);
% sensitivityVFs - generates the sensitivity-based virtual fields based on
%                   the total/incremental stress sensitivity using a virtual mesh
%       Input:
%           -refmap - A map to be mapped onto  piece-wise basis to create
%               virtual fields. Array [nPointsY x nPointsX x nComp x
%               nTimes]
%               nComp is the number of unique tensor components (3 for
%                   small deformation, 4 for large)
%           -meshData - meshData structure built with generateVirtualMesh
%           -options - structure:
%             fields:
%                   nlgeom (0/1) - large deformation on/off 
%                                   If 1 1st Piola-Kirchhoff stress tensor
%                                   is assumed for VFs
% see also generateVirtualMesh

% Replace NaNs with 0
refmap(isnan(refmap)) = 0;

% Unfold mesh properties
Bglob = meshData.Bglob;
Binv = meshData.Binv;
actDofs = meshData.actDofs;
BC_settings = meshData.BC_settings;
vCoordsGrid = meshData.vCoordsGrid;
indexlist = meshData.indexlist;

% Number of mesh DoFs
nDofs = size(Bglob,2);

% Get size of the problem
[sz_x, sz_y, ~, sz_t] = size(refmap);

% Predefine outputs
if options.nlgeom %large deformation
    % Virtual fields
    VF.eps = zeros(sz_x, sz_y, 4, sz_t);
    % Virtual displacements on the edges
    VF.u = zeros(sz_t,2,4);
else %small deformation
    VF.eps = zeros(sz_x, sz_y, 3, sz_t);
    VF.u = zeros(sz_t,2,4);
end

% Virtual displacements at each data point
VU = zeros(sz_x, sz_y, 2, sz_t);

%     number of data points
    nMeasPt = length(indexlist);

    % Loop over all time steps
for tstep = 1:sz_t;
    if options.nlgeom %Unfold the reference map
        currExx = refmap(:,:,1,tstep);
        currExy = refmap(:,:,2,tstep);
        currEyx = refmap(:,:,3,tstep);
        currEyy = refmap(:,:,4,tstep);
    else
        currExx = refmap(:,:,1,tstep);
        currEyy = refmap(:,:,2,tstep);
        currExy = refmap(:,:,3,tstep);
    end

    % Vector for least-square matching
    b = [currExx(indexlist); currEyy(indexlist); currExy(indexlist)];
   if options.nlgeom
       b = [b;currEyx(indexlist)];
   end

   % Calculate virtual displacements at all nodes with pseudo-inverse of
   % virtual strain-displacement matrix
   vU = zeros(nDofs,1); %for all nodes
   vU(actDofs) = Binv*b; %for non-constrained nodes
   
%    Apply Boundary Conditions
    vU = applyBCs(vU, BC_settings, vCoordsGrid);
    
%     Calculate virtual strains
    ve = Bglob*vU;

%     Store calculated fields
    if ~options.nlgeom           
        VFXX = NaN(sz_x, sz_y);
        VFXX(indexlist) = ve(1:nMeasPt);
        VF.eps(:,:,1,tstep) = VFXX;
        
        VFYY = NaN(sz_x, sz_y);
        VFYY(indexlist) = ve(nMeasPt+1:2*nMeasPt);
        VF.eps(:,:,2,tstep) = VFYY;
        
        VFXY = NaN(sz_x, sz_y);
        VFXY(indexlist) = ve(2*nMeasPt+1:3*nMeasPt);
        VF.eps(:,:,3,tstep) = VFXY;
        
    else
        VFXX = NaN(sz_x, sz_y);
        VFXX(indexlist) = ve(1:nMeasPt);
        VF.eps(:,:,1,tstep) = VFXX;

        VFYY = NaN(sz_x, sz_y);
        VFYY(indexlist) = ve(nMeasPt+1:2*nMeasPt);
        VF.eps(:,:,4,tstep) = VFYY;        

        VFXY = NaN(sz_x, sz_y);
        VFXY(indexlist) = ve(2*nMeasPt+1:3*nMeasPt);
        VF.eps(:,:,2,tstep) = VFXY;        
        
        VFYX = NaN(sz_x, sz_y);
        VFYX(indexlist) = ve(3*nMeasPt+1:4*nMeasPt);
        VF.eps(:,:,3,tstep) = VFYX;
    end

    % Virtual displacements at all data points (for dynamics)
    vU_all_X = meshData.NGlob*vU(1:2:end-1);
    vU_all_Y = meshData.NGlob*vU(2:2:end);
    %Virtual Displacements in x direction
    VU_curr = NaN(sz_x, sz_y);
    VU_curr(indexlist) = vU_all_X;
    VU(:,:,1,tstep) = VU_curr;

    % Virtual Displacements in y direction
    VU_curr = NaN(sz_x, sz_y);
    VU_curr(indexlist) = vU_all_Y;
    VU(:,:,2,tstep) = VU_curr;
    
    %Mean virtual displacements at all loading edges
    VF.u(tstep,1,1) = mean(vU(vCoordsGrid(1,:)*2-1));
    VF.u(tstep,1,2) = mean(vU(vCoordsGrid(:,1)*2-1));   
    VF.u(tstep,1,3) = mean(vU(vCoordsGrid(end,:)*2-1));
    VF.u(tstep,1,4) = mean(vU(vCoordsGrid(:,end)*2-1));

    
    if meshData.YDownDecreaseFlag
        dir = 1;
    else
        dir = -1;
    end
    VF.u(tstep,2,1) = dir*mean(vU(vCoordsGrid(1,:)*2));
    VF.u(tstep,2,2) = dir*mean(vU(vCoordsGrid(:,1)*2));
    VF.u(tstep,2,3) = dir*mean(vU(vCoordsGrid(end,:)*2));
    VF.u(tstep,2,4) = dir*mean(vU(vCoordsGrid(:,end)*2));
    
end


end

function [vU] = applyBCs(vU, settings, vCoordsGrid);

    % Apply BC according to settings by master-slave scheme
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
        if settings(1,edge) == 0
        elseif settings(1,edge) == 1
            vU(edgeDofsX) = 0;
        elseif settings(2,edge) == 2
            vU(slaveDofs(1,:)) = vU(masterDofs(1));
        end
        % Set y-direction
        if settings(2,edge) == 0
        elseif settings(2,edge) == 1
            vU(edgeDofsY) = 0;
        elseif settings(2,edge) == 2
            vU(slaveDofs(2,:)) = vU(masterDofs(2));
        end
    end
end