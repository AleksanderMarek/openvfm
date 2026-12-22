function s_out = stressPullback(s_in, F, eps33);
% This function pulls back Cauchy stress from deformed configuration to 
% stress tensor in undeformed configuration (to 1-st Piola-Kirchoff stress)

    F.J = F.J.*(1+eps33); %if Jacobian is reconstructed with eps33
%     F.J = ones(size(F.J)); %Can be uncommented if just isovolumetric flow
%     is assumed

    s_out.c11 = F.J.*(F.inv.c11.*s_in.c11+F.inv.c12.*s_in.c12);
    s_out.c12 = F.J.*(F.inv.c11.*s_in.c12+F.inv.c12.*s_in.c22);
    s_out.c21 = F.J.*(F.inv.c21.*s_in.c11+F.inv.c22.*s_in.c12);
    s_out.c22 = F.J.*(F.inv.c21.*s_in.c12+F.inv.c22.*s_in.c22);

end
