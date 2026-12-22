function [phi, VW] = costFunction(stress, VF, FGlob, area, options)
    % This function evaluates the value of cost function using
    % reconstructed stress and a number of virtual fields
    
    % Outputs:
%     - phi - Value of the cost function (single number for fmincon / 
%             a vector for lsqnonlin)
%     - VW - structure containing information about virtual work (internal/
%            external / residuals) for every VFs used
    
    % Preallocate phi
    switch options.solver
        case 'fmincon'
            phi = 0; % Single number
        case 'lsqnonlin'
            phi = zeros(1,length(fieldnames(VF))*length(FGlob)); %vector of residuals for every timestep
    end
    
    % Convert 2D area to 4D area (to be compatible with stress tensor)
    if ndims(area) == 2
        area = repmat(area,1,1,size(stress,3),size(stress,4));
    end
    % Preallocate virtual work output
    VW = struct();
    
    % Get list of virtual fields
    fieldslist = fieldnames(VF);
    
    % Number of time steps
    n_times = length(FGlob);
    
    % Loop over each VF
    for field = 1:length(fieldslist);
        % Name of VF
        cfield = fieldslist{field};
        % Calculate IVW
        IVW = stress.*VF.(cfield).eps.*area;
        % Replace NaNs with 0
        IVW(isnan(IVW)) = 0;
        % Transform it to a vector corresponding to IVW at each time step
        IVW = squeeze(sum(sum(sum(IVW,1),2),3));
        % Calculate EVW
        EVW = FGlob.*VF.(cfield).u(:,2,1);
        
        % Check if scaling has to be used
        if options.VF_scaling
            % Sort IVW contributions with their absolute value
            sortIVW = sort(abs(IVW), 'descend');
            % Use only a number of steps for scaling
            numSteps = floor(options.VFscale*size(stress,4));
            % If numSteps = 0, use max(abs(IVW))
            if numSteps == 0;
                numSteps = 1;
            end
            % Calculate mean of selected time steps
            meanIVW = mean(sortIVW(1:numSteps));
            % If mean = 0, don't scale
            if meanIVW == 0
                meanIVW = 1;
            end
            % Calculate scaling parameter
            alpha = (1/meanIVW);
        else % If scaling is not needed
            alpha = 1;
        end
        
        switch options.solver
            case 'fmincon'
                % Calculate residual
                res = alpha^2*(IVW-EVW).^2;
                % Add residual to phi
                phi = phi + sum(res(:));
            case 'lsqnonlin'
                % Append residuals for every time step to phi
                phi((field-1)*n_times+1:field*n_times) = alpha*(IVW-EVW);
        end
        
        % Save VW data into VW structure
        VW.(cfield).scaled.IVW = [0;IVW*alpha];
        VW.(cfield).unscaled.IVW = [0;IVW];    
        VW.(cfield).scaled.EVW = [0; EVW*alpha];
        VW.(cfield).unscaled.EVW = [0; EVW];
        VW.(cfield).scaled.res = [VW.(cfield).scaled.EVW-VW.(cfield).scaled.IVW];
        VW.(cfield).unscaled.res = [VW.(cfield).unscaled.EVW-VW.(cfield).unscaled.IVW];
        VW.(cfield).alpha = alpha(1,1);
    end %looping over all VFs
    



end