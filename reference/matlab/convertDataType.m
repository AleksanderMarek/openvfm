function out = convertDataType(in, testProp, options);
% This function converts input (in structure form) to a 4D tensor using
% information from indexlist vector and size of whole ROI (X)

    X = testProp.X;
    indexlist = testProp.indexlist;
    
    if options.nlgeom %Check for formulation
        % nlgeom - 4 components
        out = NaN(size(X,1), size(X,2), 4, size(in.c11,2));
    else
        % no nlgeom - 3 components
        out = NaN(size(X,1), size(X,2), 3, size(in.c11,2));
    end
    
    % Loop over each time step in data
    for t = 1:size(in.c11,2)
        % Preallocate 2D matrix for c11
        curr_frame = NaN(size(X));
        curr_frame(indexlist) = in.c11(:,t);
        % Append c11 data
        out(:,:,1,t) = curr_frame;
        if options.nlgeom
            % Preallocate 2D matrix for c12
            curr_frame(indexlist) = in.c12(:,t);
            % Append c12 data
            out(:,:,2,t) = curr_frame;
            % Preallocate 2D matrix for c21
            curr_frame(indexlist) = in.c21(:,t);
            % Append c21 data
            out(:,:,3,t) = curr_frame;
            % Preallocate 2D matrix for c22
            curr_frame(indexlist) = in.c22(:,t);
            % Append c22 data
            out(:,:,4,t) = curr_frame;  
        else
            % Preallocate 2D matrix for c22
            curr_frame(indexlist) = in.c22(:,t);
            % Append c22 data
            out(:,:,2,t) = curr_frame;
            % Preallocate 2D matrix for c12
            curr_frame(indexlist) = in.c12(:,t);
            % Append c12 data
            out(:,:,3,t) = curr_frame;
        end
    end
    


end