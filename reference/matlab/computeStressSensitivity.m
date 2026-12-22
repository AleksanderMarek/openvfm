function [ISS,SS] = computeStressSensitivity(stressRef, params, options, strain, F, Rmatdef, time, testProp);
%   This function is used to calculate incremental stress sensitivity
%   corresponding to every parameter in the constitutive model. The
%   function varies material parameters one at a time and calculate
%   corresponding stress state which is then compared to the reference
%   stress state. 

% Number of constitutive parameters sought
    n_params = length(params);

% Preallocate output variable
    ISS = struct();
    SS = struct();
    
% Loop over constitutive parameters
for par_num = 1:n_params;
    % Vary parameter value
    dparams = params; dparams(par_num) = (1-options.dX)*dparams(par_num);
    if ~options.elastic_id
        dparams = [options.elastic,dparams];
    end
    % Calculate corresponding stress state    
    switch options.yield
        case 'Mises'
            [dstress, ~, ~, ~, ~, eps33] = vonMisesPlasticity(dparams,strain, options, Rmatdef); %reconstruct stress
        case 'Hill'
            opt.tol = options.tol;
            opt.stiffness = 0;
            opt.hardening = options.hardening;
            [dstress,~,~,~, eps33] = HillPlasticityMex(dparams,strain,opt,Rmatdef);   
        case 'Yld2000'
            opt.tol = options.tol;
            opt.hardening = options.hardening;
            [dstress,~,eps33] = Yld2000_2D_Plasticity_mex(strain, [dparams, 6], opt, Rmatdef);
    end
    
    % Pull-back Cauchy stress to the reference configuration
    if options.nlgeom
        dstressPK = stressPullback(dstress, F, eps33);
    else 
        dstressPK = dstress;
    end
 
    % Convert stress data format to 4D 
     dstressPK = convertDataType(dstressPK, testProp, options);
    % Calculate stress sensitivity 
    SS.(['par',num2str(par_num)]) = stressRef-dstressPK;
    
    % Define time mask to normalize incremental stress sensitivity by
    % length of time between each time step
    time_mask = zeros(1,1,1,length(time.dt));
    time_mask(1,1,1,:) = time.dt;
    time_mask = repmat(time_mask, size(SS.(['par',num2str(par_num)]),1), size(SS.(['par',num2str(par_num)]),2), size(SS.(['par',num2str(par_num)]),3), 1);
    
    % Calculate incremental stress sensitivity. First step = 0
    ISS.(['par',num2str(par_num)]) = zeros(size(SS.(['par',num2str(par_num)])));
    ISS.(['par',num2str(par_num)])(:,:,:,2:end) = (SS.(['par',num2str(par_num)])(:,:,:,2:end)-...
                                                    SS.(['par',num2str(par_num)])(:,:,:,1:end-1));
                                                
    if options.sensVF_timescale
        % Normalize incremental stress sensitivity by time
        ISS.(['par',num2str(par_num)]) = ISS.(['par',num2str(par_num)])./time_mask;  
    end


end
        

end