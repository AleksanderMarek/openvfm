function [deformation] = deformationGradient(Ux,Uy,X,Y, indexlist, ang);
% This function calculates kinematic fields based on displacements using
% central finite difference. 


% Outputs:
% deformation: structure containing deformation fields
%   strain: matrix [nPointsY x nPointsX x 3] containing 3 strain components
%           for every point
%   Rmatdef: matrix [nPointsY x nPointsX x 4] containing 4 tensor
%            components for every points. Rmatdef = Rmat*R where Rmat
%            projects global csys to material csys and R is rotation tensor
%   F: matrix [nPointsY x nPointsX x 4] containing 4 tensor
%            components for every points. F is deformation gradient
%   Finv: matrix [nPointsY x nPointsX x 4] containing 4 tensor
%            components for every points. Finv is an inverse of deformation
%            gradient
%   J: matrix [nPointsY x nPointsX x 1] containing Jacobian (det(F)) 
%            for every point.

% Should edge data be discarded - this is to discard one-sided finite
% difference data points, as they suffer from bad accuracy
edgeCorrection = 1;

% Define transformation to material csys
Rmat = [cosd(ang) -sind(ang); sind(ang) cosd(ang)];

% Preallocate memory of deformation gradient
deformation = struct();
deformation.F = NaN(size(X,1), size(X,2), 4);
deformation.Finv = NaN(size(X,1), size(X,2), 4);
deformation.J = NaN(size(X));
deformation.strain = NaN(size(X,1), size(X,2), 3);
deformation.Rmatdef = NaN(size(X,1), size(X,2), 4);

% Check whether Y-axis is increasing or decreasing downwards
diffY = diff(Y,1,1);
if mean(diffY(:), 'omitnan')
    Yincr_up_flag = 1;
else
    Yincr_up_flag = 0;           
end

% Preallocate points to extrapolate data to
artefactPoints = [];
validPoints = [];


% Loop over every data point (non-NaN) 
for pt = 1:length(indexlist);
    % Get subscripts
    [ii,jj] = ind2sub(size(X), indexlist(pt));
    
    % Calculate pitch
    pitchX = getPitch(ii, jj, X, 2);
    pitchY = getPitch(ii, jj, Y, 1);
    pitch = mean(abs([pitchX,pitchY]), 'omitnan');
    if isnan(pitch) || isinf(pitch)
        disp([ii,jj])
        error('Point has a NaN pitch')
    end

    % Calculate deformation gradient using central finite difference
    [F, singleDerivativeFlag, successFlag] = calculateDeformationGradient(ii,jj,X,Ux,Uy,pitch, Yincr_up_flag, edgeCorrection);
    
    % Flag point to discard it
    if singleDerivativeFlag || ~successFlag
        artefactPoints = cat(1, artefactPoints, indexlist(pt));
    end
    
    % Flag point to save it
    if successFlag
        validPoints = cat(1, validPoints, indexlist(pt));
    end
    
    % Store deformation gradient
    deformation.F(ii,jj,1) = F(1,1);
    deformation.F(ii,jj,2) = F(1,2);
    deformation.F(ii,jj,3) = F(2,1);
    deformation.F(ii,jj,4) = F(2,2);
    
    if all(~isnan(F)); %if all components are non-NaN
        B = F*F'; % get left Cauchy-Green strain tensor
        V = sqrtm(B); %get left stretch tensor
        R = V\F; %Rotation matrix
        
        El = logm(V); % Compute Hencky strain and store it in deformation
        deformation.strain(ii,jj,1) = El(1,1);
        deformation.strain(ii,jj,3) = (El(1,2)+El(2,1))/2;
        deformation.strain(ii,jj,2) = El(2,2);
        
        % Compute Rmatdef and store it in deformation
        Rmatdef = R'*Rmat';
        deformation.Rmatdef(ii,jj,1) = Rmatdef(1,1);
        deformation.Rmatdef(ii,jj,2) = Rmatdef(1,2);
        deformation.Rmatdef(ii,jj,3) = Rmatdef(2,1);
        deformation.Rmatdef(ii,jj,4) = Rmatdef(2,2);
        
        % Compute inverse of F and store it
        Finv = inv(F);
        deformation.Finv(ii,jj,1) = Finv(1,1);
        deformation.Finv(ii,jj,2) = Finv(1,2);
        deformation.Finv(ii,jj,3) = Finv(2,1);
        deformation.Finv(ii,jj,4) = Finv(2,2);
        
        % Compute Jacobian and store it
        deformation.J(ii,jj) = det(F);
    end % if all components are non-NaN
 
    
end % loop over all data points

% Extrapolate deformation gradient to points on edges

nPlanePts = size(X,1)*size(X,2);
Fint11 = scatteredInterpolant(X(validPoints), Y(validPoints), deformation.F(validPoints), 'linear');
Fint12 = scatteredInterpolant(X(validPoints), Y(validPoints), deformation.F(validPoints+nPlanePts), 'linear');
Fint21 = scatteredInterpolant(X(validPoints), Y(validPoints), deformation.F(validPoints+nPlanePts*2), 'linear');
Fint22 = scatteredInterpolant(X(validPoints), Y(validPoints), deformation.F(validPoints+nPlanePts*3), 'linear');

% Loop over all points for correction and recompute F and other kinematic
% fields
for pt = 1:length(artefactPoints);
    [ii,jj] = ind2sub(size(X), artefactPoints(pt));
    F = [Fint11(X(ii,jj),Y(ii,jj)), Fint12(X(ii,jj),Y(ii,jj));
        Fint21(X(ii,jj),Y(ii,jj)), Fint22(X(ii,jj),Y(ii,jj))];
    
    deformation.F(ii,jj,1) = F(1,1);
    deformation.F(ii,jj,2) = F(1,2);
    deformation.F(ii,jj,3) = F(2,1);
    deformation.F(ii,jj,4) = F(2,2);
    if all(~isnan(F)); %if all components are non-NaN
        B = F*F'; % get left Cauchy-Green strain tensor
        V = sqrtm(B); %get left stretch tensor
        R = V\F; %Rotation matrix
        
        El = logm(V); % Compute Hencky strain and store it in deformation
        deformation.strain(ii,jj,1) = El(1,1);
        deformation.strain(ii,jj,3) = (El(1,2)+El(2,1))/2;
        deformation.strain(ii,jj,2) = El(2,2);
        
        % Compute Rmatdef and store it in deformation
        Rmatdef = R'*Rmat';
        deformation.Rmatdef(ii,jj,1) = Rmatdef(1,1);
        deformation.Rmatdef(ii,jj,2) = Rmatdef(1,2);
        deformation.Rmatdef(ii,jj,3) = Rmatdef(2,1);
        deformation.Rmatdef(ii,jj,4) = Rmatdef(2,2);
        
        % Compute inverse of F and store it
        Finv = inv(F);
        deformation.Finv(ii,jj,1) = Finv(1,1);
        deformation.Finv(ii,jj,2) = Finv(1,2);
        deformation.Finv(ii,jj,3) = Finv(2,1);
        deformation.Finv(ii,jj,4) = Finv(2,2);
        
        % Compute Jacobian and store it
        deformation.J(ii,jj) = det(F);
    end % if all components are non-NaN
end

end %function



function [edge_flag, pt_char] = isEdgePoint(ii,jj,sz,dim)

% This function checks whether given point is on the edge of region of
% interest and in case returns which edge does it belong to
    edge_flag = 0;
    pt_char = 'center';
    switch dim
        case 1 %check for horizontal edge
            if ii == 1  %top edge
                edge_flag = 1;
                pt_char = 'top';
            elseif ii == sz(1) %bottom edge
                edge_flag = 1;
                pt_char = 'bot';                
            end
        case 2 %check for vertical edge
             if jj == 1 %left edge
                 edge_flag = 1;
                 pt_char = 'left';
             elseif jj == sz(2) %right edge
                 pt_char = 'right';
                 edge_flag = 1;
             end
    end
end

function pitch = getPitch(ii,jj,X,dim);

% This function calculates local pitch between neighbouring points

    if ~isEdgePoint(ii,jj, size(X), dim); %if given point is central
        switch dim
            case 2 %calculate pitch in X direction using central difference and two one-sided differences
                pitch = [(X(ii,jj+1)-X(ii,jj-1))/2, (X(ii,jj+1)-X(ii,jj)), (X(ii,jj)-X(ii,jj-1))];
                pitch = pitch(find(isnan(pitch)==0,1));
            case 1 %calculate pitch in Y direction using central difference and two one-sided differences
                pitch = [(X(ii+1,jj)-X(ii-1,jj))/2, (X(ii+1,jj)-X(ii,jj)), (X(ii,jj)-X(ii-1,jj))];
                pitch = pitch(find(isnan(pitch)==0,1));
        end
    else %if it is an edge point, use single sided difference
        switch dim
            case 2 % vertical edge
                if jj == 1 %left edge
                    pitch = X(ii,jj+1)-X(ii,jj);
                elseif jj == size(X,2) %right edge
                    pitch = X(ii,jj)-X(ii,jj-1);
                end
            case 1 %horizontal edge
                if ii == 1 %top edge
                    pitch = X(ii+1,jj)-X(ii,jj);
                elseif ii == size(X,1); %bottom edge
                    pitch = X(ii,jj)-X(ii-1,jj);
                end
        end
    end
end

function [F, singleDerivativeFlag, successFlag] = calculateDeformationGradient(ii,jj,X,Ux,Uy,pitch, Yincr_up_flag, edgeCorrection)

% This function calculates deformation gradient using central finite
% difference

    % Flag for central finite difference
    singleDerivativeFlag = 0;
    % Flag for constructing entire F
    successFlag = 0;
    % set pitches
    pitchX = pitch;
    if Yincr_up_flag %if Y coordinates are decreasing downwards
        pitchY = -pitch;
    else
        pitchY = pitch;
    end
    % Calculate finite difference in X dir
    [edge_flag_X, pt_char] = isEdgePoint(ii,jj,size(X),2);
    F = nan(2,2); %Preallocate results
    % if edge
    if edge_flag_X
        switch pt_char %for left edge take single sided difference to right
            case 'left'
                F(1,1) = (Ux(ii,jj+1)-Ux(ii,jj))/pitchX;
                F(2,1) = (Uy(ii,jj+1)-Uy(ii,jj))/pitchX;
            case 'right' %for right edge take single sided difference to left
                F(1,1) = (Ux(ii,jj)-Ux(ii,jj-1))/pitchX;
                F(2,1) = (Uy(ii,jj)-Uy(ii,jj-1))/pitchX;
        end
    else %if interior calculate central and single sided differences
        dUxdX = [(Ux(ii,jj+1)-Ux(ii,jj-1))/pitchX/2,...
                  Ux(ii,jj+1)-Ux(ii,jj)/pitchX,...
                  Ux(ii,jj)-Ux(ii,jj-1)/pitchX];
        if all(isnan(dUxdX)) %if all differences are NaN remove point from consideration
            dUxdX = NaN;
        else
            ind = find(isnan(dUxdX)==0,1); 
            if edgeCorrection && ind ~= 1 %if there is no central difference disregard point
                F(1,1) = NaN;
                singleDerivativeFlag = 1;
            else
                F(1,1) = dUxdX(ind);
            end
        end
        % Repeat procedure for dUydX
        dUydX = [(Uy(ii,jj+1)-Uy(ii,jj-1))/pitchX/2,...
                  Uy(ii,jj+1)-Uy(ii,jj)/pitchX,...
                  Uy(ii,jj)-Uy(ii,jj-1)/pitchX];
        if all(isnan(dUydX))
            dUydX = NaN;
        else
            ind = find(isnan(dUydX)==0,1);
            if edgeCorrection && ind ~= 1 %if there is no central difference disregard point
                F(2,1) = NaN;
                singleDerivativeFlag = 1;
            else
                F(2,1) = dUydX(ind);
            end
        end
    end
    
    % Calculate finite difference in Y dir
    [edge_flag_Y, pt_char] = isEdgePoint(ii,jj,size(X),1);
    if edge_flag_Y
        switch pt_char
            case 'top'
                F(1,2) = (Ux(ii+1,jj)-Ux(ii,jj))/pitchY;
                F(2,2) = (Uy(ii+1,jj)-Uy(ii,jj))/pitchY;
            case 'bot'
                F(1,2) = (Ux(ii,jj)-Ux(ii-1,jj))/pitchY;
                F(2,2) = (Uy(ii,jj)-Uy(ii-1,jj))/pitchY;
        end
    else
        dUxdY = [(Ux(ii+1,jj)-Ux(ii-1,jj))/pitchY/2,...
                 (Ux(ii+1,jj)-Ux(ii,jj))/pitchY,...
                 (Ux(ii,jj)-Ux(ii-1,jj))/pitchY];
        if all(isnan(dUxdY)) %if all differences are NaN remove point from consideration
            dUxdY = NaN;
        else
            ind = find(isnan(dUxdY)==0,1);
            if edgeCorrection && ind ~= 1 %if there is no central difference disregard point
                F(1,2) = NaN;
                singleDerivativeFlag = 1;
            else
                F(1,2) = dUxdY(ind);
            end
        end
        dUydY = [(Uy(ii+1,jj)-Uy(ii-1,jj))/pitchY/2,...
                 (Uy(ii+1,jj)-Uy(ii,jj))/pitchY,...
                 (Uy(ii,jj)-Uy(ii-1,jj))/pitchY];
         if all(isnan(dUydY)) %if all differences are NaN remove point from consideration
            dUydY = NaN;
         else
            ind = find(isnan(dUydY)==0,1);
            if edgeCorrection && ind ~= 1 %if there is no central difference disregard point
                F(2,2) = NaN;
                singleDerivativeFlag = 1;
            else
                F(2,2) = dUydY(ind);
            end
         end
    end    
    
    if edge_flag_X || edge_flag_Y
        singleDerivativeFlag = 0;
    end
    F = F+eye(2,2);
    if all(~isnan(F))
        successFlag = 1;
    end
end

