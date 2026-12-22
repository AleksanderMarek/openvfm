function [stress, PEEQ, PE, stiff, eps33, unloadings] = HillPlasticityC_nlgeom(params, strain, options, R);

% Define outputs
stress.c11 = zeros(size(strain.c11));
stress.c22 = zeros(size(strain.c22));
stress.c12 = zeros(size(strain.c12));
PEEQ = zeros(size(strain.c11));
PE.c11 = zeros(size(strain.c11));
PE.c22 = zeros(size(strain.c22));
PE.c12 = zeros(size(strain.c12));
eps33 = zeros(size(strain.c12));
stiff = zeros(9, size(strain.c11,2), size(strain.c11, 1));
unloadings = zeros(size(strain.c12));
% Read parameters
E = params(1);
nu = params(2);
R11 = 0; R22 = 0; R33 = 0; R12 = 0;
hard_params = 0;
fail_flag = 0;
fail_points = 0;
switch options.hardening
    case 'linear'
        Y0 = params(3);
        R11 = params(3)/params(3);
        R22 = (params(3)/params(4))^2;
        R33 = R11+R22-(params(3)/params(5))^2;
        R12 = (params(3)/params(6))^2;
        H = params(7);
        hard_params = [Y0, H];
    case 'Swift'
        hard_params = params(7:9);
        s0 = hardening(0, hard_params, options.hardening);
        R11 = (s0/params(3))^2;
        R22 = (s0/params(4))^2;
        R33 = R11+R22-(s0/params(5))^2;
        R12 = (s0/params(6))^2;
    case 'Ludwik'
        hard_params = [params(3),params(7:8)];
        R11 = params(3)/params(3);
        R22 = (params(3)/params(4))^2;
        R33 = R11+R22-(params(3)/params(5))^2;
        R12 = (params(3)/params(6))^2;
    case 'Voce'
        hard_params = [params(3), params(7:8)];
        R11 = params(3)/params(3);
        R22 = (params(3)/params(4))^2;
        R33 = R11+R22-(params(3)/params(5))^2;
        R12 = (params(3)/params(6))^2;
end
    G = E/(2*(1+nu));

% Data size
n_points = size(strain.c11,1);
n_incr = size(strain.c11,2);

% Control variables
tol = options.tol;
iter_lim = 300;

% Elasticity Matrix
D = E/(1-nu^2)*[1 nu 0; nu 1 0; 0 0 0.5*(1-nu)];
lam = E/((1+nu)*(1-2*nu));
Dstar = [D, [nu*lam; nu*lam; 0]];
Dstar = [Dstar; [nu*lam, nu*lam, 0, (1-nu)*lam]]; 

% Plasticity Matrix
P = [2*R11 -R33 0 R33-2*R11;
    -R33 2*R22 0 R33-2*R22;
    0 0 2*R12 0;
    R33-2*R11 R33-2*R22 0 2*(R11+R22-R33)];


% Dummy variables
Z = eye(4,4);
Z(3,3) = 0.5;
dE = zeros(3,1);
stress_pred = zeros(3,1);

DP = D*P(1:3,1:3);

for point = 1:n_points %loop over each point
    fail_flag = 0;
    peeq = 0; %reset equivalent plastic strain
    plastic = 0; %Reset plasticity flag
    for incr = 1:n_incr; %loop over each increment
        if fail_flag
            break
        end
        peeq_curr = peeq;
        dlambda = 0; %reset plastic multiplier
%         ang = 45; Rmat = [cosd(ang) -sind(ang); sind(ang) cosd(ang)];
%         Rpt_last = [R.c11(point,incr-1), R.c12(point,incr-1);
%            R.c21(point,incr-1), R.c22(point,incr-1)];
        Rpt = [R.c11(point,incr), R.c12(point,incr);
           R.c21(point,incr), R.c22(point,incr)];
%         Rpt = Rmat*Rpt;
        if incr == 1; %calculate strain increment
            dE(1) = strain.c11(point,incr);
            dE(2) = strain.c22(point,incr);
            dE(3) = strain.c12(point,incr);
        else
%             dR = Rpt_last'*Rpt;
%             strain_old = [strain.c11(incr-1,point); strain.c22(incr-1,point); strain.c12(incr-1,point)];
%             strain_old = rotateTensor(strain_old, dR, 1);
%             dE(1) = strain.c11(incr,point)-strain_old(1);
%             dE(2) = strain.c22(incr,point)-strain_old(2);
%             dE(3) = strain.c12(incr,point)-strain_old(2);    
            dE(1) = strain.c11(point,incr)-strain.c11(point,incr-1);
            dE(2) = strain.c22(point,incr)-strain.c22(point,incr-1);
            dE(3) = strain.c12(point,incr)-strain.c12(point,incr-1);
        end
        if any(isnan(Rpt(:))) || any(isnan(dE(:))) %if any data is NaN do not compute
            break
        end
        dE = rotateTensor(dE, Rpt, 1);
        dE(3) = 2*dE(3);
        if incr == 1; %calculate stress predictior
            stress_pred = D*dE;
        else
            prev_stress = [stress.c11(point,incr-1);stress.c22(point,incr-1);
                stress.c12(point,incr-1)];
%             stress_rot = rotateTensor(prev_stress, Rpt, -1);
            stress_rot = rotateTensor(prev_stress, Rpt, 1);
            stress_pred = stress_rot+D*dE;
%             stress_pred = prev_stress+D*dE;
        end
        currStress = [stress_pred;0];
%       Calculate gradient
        grad = P*currStress;
%         Calclate current yield stress
        [Y, dYdPEEQ] = hardening(peeq, hard_params, options.hardening);
%         Y = Y0+peeq*H;
%         dYdPEEQ = H;
%         Calculate effective stress
%         sigma_eq = 0.5*currStress'*P*currStress;
        sigma_eq = (R11-0.5*R33)*stress_pred(1)^2+...
                    (R22-0.5*R33)*stress_pred(2)^2+...
                    0.5*R33*(stress_pred(1)-stress_pred(2))^2+...
                    R12*stress_pred(3)^2;           
%         Yield criterion
        if sigma_eq < Y^2; %Elastic step
            stress_rot = rotateTensor(currStress(1:3), Rpt, -1);
            stress.c11(point,incr) = stress_rot(1);
            stress.c22(point,incr) = stress_rot(2);
            stress.c12(point,incr) = stress_rot(3);
            deps33 = (-nu/(1-nu))*(dE(1)+dE(2));
            if incr > 1
                eps33(point,incr) = eps33(point,incr-1)+deps33;
                PEEQ(point,incr) = PEEQ(point,incr-1);
            else 
                eps33(point,incr) = deps33;
            end
            if options.stiffness
                stiff(:,point,incr) = D(:);
            end
            if plastic
                unloadings(point,incr) = 1;
            end
            plastic = 0;
        else %Plastic step
            plastic = 1;
            flyt = sigma_eq-Y^2;   
            res = abs(flyt);
            iter = 0;
            dlambda = getInitialNRGuess(DP,P,stress_pred,options,hard_params,peeq,Y);
            while (res>tol && iter<=iter_lim);
                sigReturnMat = eye(3,3)+dlambda*DP;
                sigReturnMat = inv(sigReturnMat);
                DsigmaDl = [-sigReturnMat*D*grad(1:3);0];
                dummy1 = grad'*DsigmaDl;
%                 dummy2 = grad'*Z*grad;
                dummy2 = grad'*currStress;
                DflytDl = dummy1-2.0*Y*dYdPEEQ*(dummy2+dlambda*dummy1)*Y/(Y^2+dYdPEEQ*dlambda*dummy2);
%                 dlambda = dlambda - flyt/DflytDl;
                if flyt/DflytDl > dlambda
%                     dlambda = 0.5*dlambda;
                    dlambda = 0.9*dlambda;
                else
                    dlambda = dlambda - flyt/DflytDl;
                end
%                 if dlambda < 0
%                     dlambda = 0.9*(dlambda+flyt/DflytDl);
%                 end
%                 Update resulting stress
                sigReturnMat = (eye(3,3)+dlambda*DP);
                currStress = [sigReturnMat\stress_pred;0.0];              
%                 Update gradient
                grad = P*currStress;
%                 Update equivalent plastic strain
                peeq_curr = peeq+ dlambda*grad'*currStress/Y;
                [Y, dYdPEEQ] = hardening(peeq_curr, hard_params, options.hardening);
%                 Y = Y0 + peeq_curr*H;
%                 dYdPEEQ = H;
                sigma_eq = 0.5*currStress'*P*currStress;
%                 sigma_eq = (R11-0.5*R33)*currStress(1)^2+...
%                     (R22-0.5*R33)*currStress(2)^2+...
%                     0.5*R33*(currStress(1)-currStress(2))^2+...
%                     R12*currStress(3)^2;
                flyt = sigma_eq-Y^2;
                res = abs(flyt);
%                 res = sqrt((flyt));
                iter = iter+1;
                if iter == iter_lim
%                     fprintf('Convergence has not been reached at point %d and increment %d \n', int16(point), int16(incr))
                    fail_flag = 1;
                    fail_points = fail_points+1;
                    stress.c11(point,incr:end) = NaN;
                    stress.c22(point,incr:end) = NaN;
                    stress.c12(point,incr:end) = NaN;
                    break
                end
            end
            PEEQ(point,incr) = peeq_curr;
            peeq = peeq_curr;
%             Rotate stress forward
            stress_rot = rotateTensor(currStress(1:3), Rpt, -1);
%             stress_rot = currStress(1:3);
            stress.c11(point,incr) = stress_rot(1);%currStress(1);
            stress.c22(point,incr) = stress_rot(2);%currStress(2);
            stress.c12(point,incr) = stress_rot(3);%currStress(3);
            dpe = dlambda*grad;
            dee = dE-dpe(1:3);
%             dpe33 = dpe(4);
%             Rotate internal variables forward
%             dpe = rotateTensor(dpe(1:3), Rpt, 1);
%             dee = rotateTensor(dee, Rpt, 1);
            deps33 = (-nu/(1-nu))*(dee(1)+dee(2))+dpe(4);
%             deps33 = (-nu/(1-nu))*(dee(1)+dee(2))+dpe33;
            if incr > 1;
                pe_old = rotateTensor([PE.c11(point,incr-1); PE.c22(point,incr-1);
                    PE.c12(point,incr-1)], Rpt, -1);
                PE.c11(point,incr) = pe_old(1)+dpe(1); 
                PE.c22(point,incr) = pe_old(2)+dpe(2); 
                PE.c12(point,incr) = pe_old(3)+dpe(3); 
%                 PE.c11(incr,point) = PE.c11(incr-1,point)+dpe(1); 
%                 PE.c22(incr,point) = PE.c22(incr-1,point)+dpe(2); 
%                 PE.c12(incr,point) = PE.c12(incr-1,point)+dpe(3); 
                eps33(point,incr) = eps33(point,incr-1)+deps33;
                
            else
                PE.c11(point,incr) = dpe(1); 
                PE.c22(point,incr) = dpe(2); 
                PE.c12(point,incr) = dpe(3); 
                eps33(point,incr) = deps33;
            end
            if options.stiffness
%                 A11 = inv(Dstar)+dlambda*P;
%                 A12 = P*currStress;
%                 A21 = P*currStress*(2-4*dlambda*dYdPEEQ);
%                 A22 = -2*dYdPEEQ*currStress'*P*currStress;
%                 A = [A11, A12; A21' A22];
%                 A = inv(A);
%                 Dep = A(1:3,1:3);
                
                A11 = inv(D)+dlambda*P(1:3,1:3);
                A12 = P(1:3,1:3)*currStress(1:3);
                A21 = P(1:3,1:3)*currStress(1:3)*(2-4*dlambda*dYdPEEQ);
                A22 = -2*dYdPEEQ*currStress(1:3)'*P(1:3,1:3)*currStress(1:3);
                A = [A11, A12; A21' A22];
                A = inv(A);
                Dep2 = A(1:3,1:3);
                stiff(:, point, incr) = Dep2(:);
            end
        end
    end
                
end
if fail_points>0;
%   stress.c11 = 0*stress.c11;
%   stress.c12 = 0*stress.c12;
%   stress.c22 = 0*stress.c22;
    fprintf('Total number of points not converged was: %d (%2.0f%%)\n', int16(fail_points), fail_points/n_points*100);
end

end
function y = rotateTensor(x, R,dir);
    y = zeros(3,1);
    if dir == -1
%         Rrot.c12 = R.c21;
%         Rrot.c21 = R.c12;
%         R.c21 = Rrot.c21;
%         R.c12 = Rrot.c12;
    R = R';
    end
%     y(1) = x(1).*R.c11(pt,t).^2 + 2*R.c11(pt,t).*R.c12(pt,t).*x(3) + R.c12(pt,t).^2.*x(2);
%     y(2) = R.c21(pt,t).^2.*x(1) + 2*R.c22(pt,t).*R.c21(pt,t).*x(3) + R.c22(pt,t).^2.*x(2);
%     y(3) = R.c21(pt,t).*R.c11(pt,t).*x(1) + (R.c21(pt,t).*R.c12(pt,t)+R.c11(pt,t).*R.c22(pt,t)).*x(3)+...
%         R.c22(pt,t).*R.c12(pt,t).*x(2);
    y(1) = x(1).*R(1,1).^2 + 2*R(1,1).*R(1,2).*x(3) + R(1,2).^2.*x(2);
    y(2) = R(2,1).^2.*x(1) + 2*R(2,2).*R(2,1).*x(3) + R(2,2).^2.*x(2);
    y(3) = R(2,1)*R(1,1).*x(1) + (R(2,1).*R(1,2)+R(1,1).*R(2,2)).*x(3)+...
        R(2,2).*R(1,2).*x(2);
end

    function [sy,dYdPEEQ] = hardening(peeq,hard_params,hard_type);
    sy = 0.;
    dYdPEEQ = 0.;
        switch hard_type
            case 'linear'
                sy = hard_params(1)+peeq*hard_params(2);
                dYdPEEQ = hard_params(2);
            case 'Swift'
                sy = hard_params(1)*(hard_params(2)+peeq).^hard_params(3);
                if peeq == 0
                    peeq = 1e-10;
                end
                dYdPEEQ = hard_params(3)*hard_params(1)*(hard_params(2)+peeq).^(hard_params(3)-1.0);
            case 'Ludwik'
                sy = hard_params(1)+hard_params(2)*peeq.^(hard_params(3));
                if peeq == 0
                    peeq = 1e-10;
                end
                dYdPEEQ = hard_params(2)*hard_params(3)*peeq.^(hard_params(3)-1);
            case 'Voce'
                sy = hard_params(1)+hard_params(2)*(1-exp(-peeq*hard_params(3)));
                dYdPEEQ = hard_params(3)*hard_params(2)*exp(-peeq*hard_params(3));
        end
    end
    
    function guess = getInitialNRGuess(DP,P,stress_pred,options,hard_params,peeq,Y)
        initialBounds = [1e-6 2e-6];
        bounds = initialBounds;
        guess = -1000;
        while guess < 0;
           resBounds = [calculatePlasticError(DP,P,stress_pred,options,hard_params,peeq,Y,bounds(1)),...
               calculatePlasticError(DP,P,stress_pred,options,hard_params,peeq,Y,bounds(2))];
           a = (resBounds(2)-resBounds(1))/(bounds(2)-bounds(1));
           b = resBounds(1)-a*bounds(1);
           guess = -b/a;
           bounds = bounds*0.01;
        end
    
    
    end
    
    
    function res = calculatePlasticError(DP,P,stress_pred,options,hard_params,peeq,Y,dlambda)
                sigReturnMat = (eye(3,3)+dlambda*DP);
                currStress = [sigReturnMat\stress_pred;0.0];              
%                 Update gradient
                grad = P*currStress;
%                 Update equivalent plastic strain
                peeq_curr = peeq+ dlambda*grad'*currStress/Y;
                [Y, dYdPEEQ] = hardening(peeq_curr, hard_params, options.hardening);
%                 Y = Y0 + peeq_curr*H;
%                 dYdPEEQ = H;
                sigma_eq = 0.5*currStress'*P*currStress;
%                 sigma_eq = (R11-0.5*R33)*currStress(1)^2+...
%                     (R22-0.5*R33)*currStress(2)^2+...
%                     0.5*R33*(currStress(1)-currStress(2))^2+...
%                     R12*currStress(3)^2;
                flyt = sigma_eq-Y^2;
                res = (flyt);
    end
