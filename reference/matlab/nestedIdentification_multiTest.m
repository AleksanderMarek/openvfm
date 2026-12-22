function     [optiParams, fval, output_struct] = nestedIdentification_multiTest(inpParams, testData, meshData,...
            options, LB, UB, TypX);
%% Documentation
% This function is an implementation of the non-linear Virtual Fields
% Method. It is based on searching material parameters values that minimise
% the difference between Internal and External Virtual Work using
% full-field measurements.

% == VIRTUAL FIELDS ==
% Two types of virtual fields are allowed:
%   -UDVFs (manual) - manually defined over region of interest [1]
%   -SBVFs (sensitivity) - Virtual fields are generated from incremental
%   stress sensitivity to each of constitutive parameters, [2,3]

% == SELECTIVE UPDATING ==
% In order to improve runing times, selective updating has been
% implemented; The new virtual fields are generated only if optimisation
% algorithm is close to converging (Change in cost function < upd_tol). The
% upd_tol is set up initially and every time new VFs are generated it is
% divided by upd_tol_tune which allows to perform updates initially rarely,
% and then more frequently as the algorithm converges to the minimum. In
% order to prevent the algorithm from stoping when new VFs are generated,
% the real value of cost function is modified with correctionFactor which
% artificially allows the algorithm to keep runing when a local minimum is
% encountered due to the update of VFs. When the optimisation is finished the
% real cost function value can be obtained just be subtracting aggregated
% correctionFactor. Subfunction 'updVF' controls updating virtual fields.


% == PLOTS == 
% Three plot functions are available:
%  -@fvalplot - Plots value of modified cost function for each iteration in
%  a logscale. The colors of markers have following meaning:
%       -green: In this iteration new set of Virtual Fields has be
%       evaluated
%       -red: Virtual Fields from previous iterations were used
%       -black: Optimisation terminated
%   -@barplotfun - Plots current state of parameters scaled by reference
%   values.

% Input:
%   -inpParams - vector containing initial guess
%   -testData - structure containing data from test
%   -meshData - structure containing all data about virtual mesh
%   constructed in the main program
%   -options - structure containing all settings
%   -LB,UB - Lower and Upper Boundary of constrained optimisation
%   -TolX - vector with typical orders of sought parameters

% Output:
%    -optiParams - vector with identified parameters
%    -fval - final value of the cost function
%    -output_struct - structure containing basic information about the
%                     optimisation process

% References:
% [1] - Rossi, M., Pierron, F., Stamborska, M.: Application of the virtual
% fields method to large strain anisotropic plasticity. IJSS, pp. 322-355
% (2016). DOI: 10.1016/j.ijsolstr.2016.07.015

% [2] - Marek, A., Davis, F.M., Pierron, F.: Sensitivity-based virtual fields
%       for the non-linear virtual fields method. Computational Mechanics
%       60(3), 409–431 (2017). DOI 10.1007/s00466-017-1411-6

% [3] - Marek, A., Davis, F.M., Pierron, F.: Extension of the sensitivity-based 
%       virtual fields to large deformation anisotropic plasticity.
%       International Journal of Material Forming (2018)



% WRITTEN BY: Aleksander Marek (A.Marek@soton.ac.uk, aleksander.marek.pl@gmail.com)
% University of Southampton, September 2016

% == PROGRAM ==
% Preallocate Virtual Fields structure and Virtual Work (to display)
VF = struct();
VW = [];
% Initialize output
optiParams = inpParams;
% Flag if Virtual Fields have been updated (Display)
VFupdFlag = 0;
% Maintain running optimisation after VF update
correctionFactor = 10;
% Value of cost function at previous iteration
lastfval = 0;
% Number of iteration
iternum = 0;
% Set up initial tolerance for VF update
upd_tol = options.upd_tol;
% Unfold deformation
%% Create plots
    % Cost function vs iteration
        figure('name', 'Cost function value vs iteration', ...
            'units', 'normalized', 'OuterPosition', [0.68, 0.05, 0.3, 0.4])
        fplotaxes = axes;
        symbol = 'gd'; redsym = []; greensym = []; blacksym = []; 
    % Relative value of each parameter    
        figure('name', 'Current relative value of parameters', ...
            'units', 'normalized', 'OuterPosition', [0.68, 0.45, 0.3, 0.4])
        baraxes = axes;

        barlabels = options.par_labs;
        
        VWplotaxes = [];
        vwplots = [];
        VWfig = [];       
        VW_annot = [];

%% Run optimisation 

% Define plot functions
plotfun = {@updVF, @fvalplot, @barplotfun, @VWplot};

% Define additional non-linear constraints (fmincon)
constr_fun = [];

% Switch over different solvers
switch options.solver   
    case 'fmincon'
        [optiParams, fval, exitflag,output_struct] = fmincon(...
        @objfun, optiParams, [], [], [], [], LB, UB, constr_fun, ...
        optimoptions('fmincon', 'TolFun', options.funTol, 'TolX', options.tolX, ...
        'algorithm', options.solver_algorithm,'MaxFunEvals', 5000, 'Display', 'Iter',...
        'FinDiffType', options.fin_diff, 'TypicalX', TypX,...
        'OutputFcn', plotfun));
    case 'lsqnonlin'
        [optiParams, fval, residual, exitflag,output_struct,~,jac] = lsqnonlin(...
        @objfun, optiParams, [], [], ...
        optimoptions('lsqnonlin', 'TolFun', options.funTol, 'TolX', options.tolX, ...
        'algorithm', 'levenberg-marquardt','MaxFunEvals', 5000, 'Display', 'Iter',...
        'FinDiffType', options.fin_diff, 'TypicalX', TypX,...
        'OutputFcn', plotfun));
end

% Remove contribution of correctionFactor after identification was carried
% out
if strcmp(options.VFtype, 'sensitivity'); 
    switch options.solver
        case 'fmincon'
            fval = fval-correctionFactor;
        case 'lsqnonlin'
            fval = fval-correctionFactor^2;
    end
end


%% Objective function for minimisation
function [phi] = objfun(refParams) %Cost function to be minimize
% =================== INITIATE OPTIMISATION ======================
    switch options.solver
        % Preallocate cost function value
        case 'fmincon'
            phi = 0;  
        case 'lsqnonlin'
            phi = [];
    end  
    if ~options.elastic_id %if not looking for elastic parameters append them from reference
        Params = [options.elastic, refParams]; %Guessed parameters
    else 
        Params = refParams;
    end
% =================== LOOP OVER ALL TESTS ======================  
    % List of all tests included in optimisation
    testsList = fieldnames(testData);
    % Loop over all tests
    for test_id = 1:length(testsList);
        % Name of the current test
        testName = testsList{test_id};
    % =================== CALCULATE REFERENCE STRESS ======================  
        switch options.yield
            case 'Mises'
                [stress_ref, ~, ~, ~, ~, eps33] = vonMisesPlasticity(Params,...
                    testData.(testName).deformation.strain,...
                    options, testData.(testName).deformation.Rmatdef); %reconstruct stress
            case 'Yld2000'
                opt.tol = options.tol; %tolerance for stress reconstruction algorithm
                opt.hardening = options.hardening; %Type of hardening model
                % Reconstruct stress (6 added to Params is the
                % exponent in Yld2000-2D model)
                [stress_ref,~,eps33] =...
                    Yld2000_2D_Plasticity_mex(testData.(testName).deformation.strain,...
                    [Params, 6], opt, testData.(testName).deformation.Rmatdef);
            case 'Hill'
                opt.tol = options.tol; %tolerance for stress reconstruction algorithm
                opt.stiffness = 0; %save elastoplastic tangent operator
                opt.hardening = options.hardening; %Type of hardening model
                [stress_ref,~,~,~, eps33] =...
                    HillPlasticityMex(Params, testData.(testName).deformation.strain,...
                    opt, testData.(testName).deformation.Rmatdef);   
        end
        % If using large deformation formulation, pullback stress
        % to the reference configuration
        if options.nlgeom
            stress_ref = stressPullback(stress_ref, testData.(testName).deformation.F, eps33);
        end
        % Convert data from structure to 4D tensor
        stress_ref_flat = convertDataType(stress_ref, testData.(testName).dataInfo, options);
    % =================== GENERATE VIRTUAL FIELDS ======================  
        switch options.VFtype %Select type of Virtual Fields
            case 'manual' %UDVFs          
                    if ~isfield(VF,testName)
                        VF.(testName) = ManualVFs(testData.(testName).dataInfo,...
                            options.manFields, options, testData.(testName).FGlob);
                    end
            % ===========================================================        
            case 'sensitivity' %sensitivity-based VFs
                % if VFs do not exist for current test, preallocate
                if ~isfield(VF,testName)
                    VF.(testName) = struct();
                end
                % Check if VFs were carried over from previous iterations,
                % if not generate a new set
                if  ~isfield(VF.(testName), 'par1') %if given VF doesn't exist, generate it
                    % Compute incremental and total stress sensitivities
                    [ISS,SS] = computeStressSensitivity(stress_ref_flat, refParams, options, testData.(testName).deformation.strain,...
                        testData.(testName).deformation.F, testData.(testName).deformation.Rmatdef, testData.(testName).time, testData.(testName).dataInfo);
                    % Loop over each parameter and generate SBVFs using
                    % either SS or ISS
                    for i = 1:length(refParams)
                        if options.sensmap(i) % use total stress sensitivity
                            VF.(testName).(['par',num2str(i)]) = sensitivityVFs(SS.(['par',num2str(i)]), meshData.(testName), options);
                        else % use incremental stress sensitivity
                            VF.(testName).(['par',num2str(i)]) = sensitivityVFs(ISS.(['par',num2str(i)]), meshData.(testName), options);
                        end
                    end
                end
        end
    % =================== COMPUTE COST FUNCTION ====================== 
        % Evaluate the value of cost function from the
        % reconstructed stress and UD/SB VFs
        [dphi, VW.(testName)] = costFunction(stress_ref_flat, VF.(testName), testData.(testName).FGlob, testData.(testName).area, options);
        switch options.solver
            case 'fmincon'
                phi = phi+dphi;  %fmincon
            case 'lsqnonlin'
                phi = [phi,dphi]; %lsqnonlin
        end
    end
% =================== UPDATE CORRECTION FACTOR ====================== 
    if VFupdFlag %If VFs were updated, update correction Factor
        switch options.solver
            case 'fmincon'
                correctionFactor = (lastfval*0.99)-phi;
            case 'lsqnonlin'
                if norm([phi,correctionFactor])>lastfval
                    correctionFactor = 0.5*correctionFactor;
                end
        end              
        VFupdFlag = 0; %reset VFupdFlag 
    end           
% =================== MODIFY COST FUNCTION ====================== 
    switch options.solver
        case 'fmincon'
            phi = phi+correctionFactor;  %Modify cost function with correctionFactor
        case 'lsqnonlin'
            phi = [phi,correctionFactor];
    end
end %function

    function info = updVF(x, optimValues, state)
%        This function controls the process of updating virtual fields
        info = 0;
        if options.selective_upd
            if strcmp(options.VFtype,'sensitivity') 
                switch options.solver
                    case 'fmincon'
                        lastfval = optimValues.fval; %store current value of the cost function
                    case 'lsqnonlin'
                        lastfval = optimValues.resnorm; %store current value of the cost function
                end
                switch state
                    case 'iter'
                        if optimValues.firstorderopt < upd_tol; %if change<tolerance remove old virtual fields
                            if strcmp(options.VFtype, 'sensitivity') 
                                VF = struct(); %reset VFs
                            end
                            VFupdFlag = 1; %set flag that VFs were updated
                            symbol = 'gd'; %Green symbol
                            upd_tol = upd_tol/options.upd_tol_tune; %Adjust new tolerance
                        end
                end
            end
        end
    end

    function info = fvalplot(x, optimValues, state)
%         This function plots cost function value vs iteration
        info = 0;
        switch state
            case 'iter'
                iternum = iternum+1; %current iter
                switch options.solver
                case 'fmincon'
                    curr_f = optimValues.fval; %store current value of the cost function
                case 'lsqnonlin'
                    curr_f = optimValues.resnorm;
                end
                h = scatter(fplotaxes, iternum, curr_f, symbol, 'Filled');    %add new point
                if isempty(redsym) & symbol == 'rd';
                    redsym = h;
                end
                if isempty(greensym) & symbol == 'gd';
                    greensym = h;
                end
                symbol = 'rd';
                drawnow
                if optimValues.iteration == 0;
                    grid(fplotaxes, 'on');
                    xlabel(fplotaxes, 'Iteration')
                    ylabel(fplotaxes, 'Cost function values')
                    set(fplotaxes, 'YScale', 'log')
                    hold(fplotaxes, 'on')
                end
            case 'done'
                switch options.solver
                case 'fmincon'
                    curr_f = optimValues.fval; %store current value of the cost function
                case 'lsqnonlin'
                    curr_f = optimValues.resnorm;
                end
                h = scatter(fplotaxes, iternum, curr_f, 'kd', 'Filled');
                if isempty(blacksym);
                    blacksym = h;
                end
        end
    end

    function info = barplotfun(x, optimValues, state)
%         This function plots bar chart of current value of each parameter
%         scaled by the reference values
        info = 0;
        switch state
            case 'iter'
            barplot = bar(baraxes,x./options.refParams);
            set(barplot.Parent(1), 'XTickLabel', barlabels);
            grid(baraxes, 'on')
            drawnow                
        end


    end


function info = VWplot(x, optimValues, state);
%         This function plots the Internal and External Virtual Work for9
%         each virtual field used at the current iteration.
        info = 0;
        tests_id = fieldnames(VW);
        switch state
            case 'init' %Create subfigures
                        VWfig = figure('name', 'Virtual Work', 'units', 'normalized', 'OuterPosition',[0,0.05, 0.68, 0.8]);
                        [fig_set] = numSubplots(length(fieldnames(VW.(tests_id{1}))));
                        % s0
                        for sub_plot = 1:length(fieldnames(VW.(tests_id{1})));
                            VWplotaxes.(['sub',num2str(sub_plot)]) = ...
                                subplot(fig_set(1),fig_set(2),sub_plot);

                        end             
            case 'iter'
                if optimValues.iteration == 0 %Draw plots for first iteration
                    nbarplots = length(fieldnames(VWplotaxes)); %number of virtual fields
                    field_str = fieldnames(VW.(tests_id{1}));
                    % Add number of annotation
                    VW_annot.txt = annotation('textbox',...
                        'String', ['Iteration: ' num2str(optimValues.iteration)],...
                        'LineStyle', 'none', ...
                        'FontSize', 10,...
                        'FontWeight', 'bold',...
                        'Position', [0.40, 0.95, 0.2, 0.05],...
                        'HorizontalAlignment', 'center');
                    for sub = 1:nbarplots %Plot for every VF
                        % Title
                        title(VWplotaxes.(['sub',num2str(sub)]), ...
                            sprintf('Cost fun: %0.3g',...
                            sum((VW.(tests_id{1}).(field_str{sub}).scaled.res).^2)));
                        % External Virtual Work                        
                        vwplots.(['sub',num2str(sub)]).evw = ...
                            plot(VWplotaxes.(['sub',num2str(sub)]),...
                                0:length(VW.(tests_id{1}).(field_str{sub}).scaled.EVW)-1,...
                                VW.(tests_id{1}).(field_str{sub}).scaled.EVW, ...
                                '-b', 'LineWidth', 2);
                        % Add other plots    
                        hold(VWplotaxes.(['sub',num2str(sub)]), 'on');
                        % Internal Virtual Work
                        vwplots.(['sub',num2str(sub)]).ivw = ...
                            plot(VWplotaxes.(['sub',num2str(sub)]), ...
                            0:length(VW.(tests_id{1}).(field_str{sub}).scaled.IVW)-1, ...
                            VW.(tests_id{1}).(field_str{sub}).scaled.IVW,...
                            'LineStyle', 'none', 'Marker', 'x', 'Color',...
                            'red', 'MarkerFaceColor', 'red', 'LineWidth', 2);
                        % Residual
                        vwplots.(['sub',num2str(sub)]).res = ...
                            plot(VWplotaxes.(['sub',num2str(sub)]), ...
                            0:length(VW.(tests_id{1}).(field_str{sub}).scaled.res)-1,...
                            VW.(tests_id{1}).(field_str{sub}).scaled.res,...
                            '--k', 'LineWidth', 2);      
                        grid(VWplotaxes.(['sub',num2str(sub)]), 'on');
                        xlabel(VWplotaxes.(['sub',num2str(sub)]), 'Time step');
                        ylabel(VWplotaxes.(['sub',num2str(sub)]), 'Virtual Work [-]');
                        xlim(VWplotaxes.(['sub',num2str(sub)]), [0, length(VW.(tests_id{1}).(field_str{sub}).scaled.IVW)]);                                                              
                    end 
                    % Add legend
                    VW_annot.leg = legend(VWplotaxes.sub1, 'External Virtual Work',...
                        'Internal Virtual Work', 'Residual', 'Location', 'Best');
                else %iteration > 0
                    nbarplots = length(fieldnames(VWplotaxes));
                    field_str = fieldnames(VW.(tests_id{1}));
                    for sub = 1:nbarplots %update data for each subplot
                        title(VWplotaxes.(['sub',num2str(sub)]), sprintf('Cost fun: %0.3g', sum((VW.(tests_id{1}).(field_str{sub}).scaled.res).^2)));
                        set(vwplots.(['sub',num2str(sub)]).evw, 'YData', VW.(tests_id{1}).(field_str{sub}).scaled.EVW);
                        set(vwplots.(['sub',num2str(sub)]).ivw, 'YData', VW.(tests_id{1}).(field_str{sub}).scaled.IVW);
                        set(vwplots.(['sub',num2str(sub)]).res, 'YData',  VW.(tests_id{1}).(field_str{sub}).scaled.res);
                       set(VW_annot.txt, 'String', ['Iteration: ',num2str(optimValues.iteration)]);
                    end
                    delete(VW_annot.leg);
                    VW_annot.leg = legend(VWplotaxes.sub1, 'External Virtual Work',...
                        'Internal Virtual Work', 'Residual', 'Location', 'Best');
                end
                drawnow
        end
 end

end        
        
        
       