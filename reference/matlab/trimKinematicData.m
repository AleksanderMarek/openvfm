function [X,Y,area,deformation, MeshX, MeshY, Ux, Uy] = trimKinematicData(X,Y,area,deformation, MeshX, MeshY, Xdata,Ydata,Ux,Uy);
% This function takes kinematic inputs and trims ROI to selected columns/rows
%  to discard edge artefacts

    X = X(Ydata, Xdata);
    Y = Y(Ydata, Xdata);
    area = area(Ydata, Xdata);
    MeshX = MeshX([Ydata,Ydata(end)+1], [Xdata,Xdata(end)+1]);
    MeshY = MeshY([Ydata,Ydata(end)+1], [Xdata,Xdata(end)+1]);
    
    Ux = Ux(Ydata,Xdata, :);
    Uy = Uy(Ydata, Xdata, :);
    
    
    deformation.F = deformation.F(Ydata, Xdata,:,:);
    deformation.Finv = deformation.Finv(Ydata, Xdata,:,:);
    deformation.J = deformation.J(Ydata, Xdata,:);
    deformation.strain = deformation.strain(Ydata, Xdata,:,:);
    deformation.Rmatdef = deformation.Rmatdef(Ydata, Xdata,:,:);

end