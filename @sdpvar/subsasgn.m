function y = subsasgn(X,I,Y)
%SUBASGN (overloaded)

try
    if strcmp('()',I.type)
        X_is_spdvar = isa(X,'sdpvar') |  isa(X,'ndsdpvar');
        Y_is_spdvar = isa(Y,'sdpvar') |  isa(Y,'ndsdpvar');
        if X_is_spdvar && isa(Y,'ndsdpvar')
            y = subsasgn(ndsdpvar(X),I,Y);
            return
        end
        if islogical(I.subs{1})
            I.subs{1} = double(find(I.subs{1}));
        end
        if numel(I.subs)>1 && islogical(I.subs{2})
            I.subs{2} = find(I.subs{2});
        end
        if any(I.subs{1}(:) <=0)
            error('Index into matrix is negative or zero.');
        end         
        if length(I.subs)>2 && X_is_spdvar
            if isequal(I.subs{end},':')
                I.subs = {I.subs{1:end-1}};
                y = subsasgn(X,I,Y);               
            else
                y = subsasgn(ndsdpvar(X),I,Y);
            end           
            return
        end

        switch 2*X_is_spdvar+Y_is_spdvar
            case 1 
                % This code does not work properly
                % Only work if b is undefined!!?!!
                % generally ugly code...
                y = Y;
                [n_y,m_y] = size(Y);
                y_lmi_variables = y.lmi_variables;
                try
                    X0 = subsasgn(full(X),I,full(reshape(Y.basis(:,1),n_y,m_y)));
                    dim = size(X0);
                    y.basis = reshape(X0,prod(dim),1);
                    X = full(X)*0;
                    for i = 1:length(y_lmi_variables)
                        X0 = subsasgn(X,I,full(reshape(Y.basis(:,i+1),n_y,m_y)));
                        y.basis(:,i+1) = reshape(X0,prod(dim),1);
                    end
                    y.dim = dim;
                    % Reset info about conic terms
                    y.conicinfo = [0 0];
                    y.extra.opname = '';
                    y.basis = sparse(y.basis);
                    if length(dim)>2
                        y = ndsdpvar(y);
                    end                    
                catch
                    error(lasterr)
                end
            case 2
                Y = double(Y);
                if numel(I.subs)==1 && isequal(I.subs{1},':')
                    % Linear colon assignment overwrites every column.
                    y = subsasgn(zeros(X.dim),I,Y);
                    return
                end
                y = X;
                if numel(I.subs)==1 && min(X.dim)==1 && ~isempty(Y) && ...
                        all(I.subs{1}(:)<=prod(X.dim))
                    % Ordinary in-place vector updates need no index map.
                    y.basis(I.subs{1}(:),1) = Y(:);
                    y.basis(I.subs{1}(:),2:end) = 0;
                else
                    % Let numeric assignment validate the shape and apply
                    % the same growth or deletion to the coefficient rows.
                    constant = subsasgn(reshape(X.basis(:,1),X.dim),I,Y);
                    active = find(any(X.basis(:,2:end),2));
                    source = sparse(active,ones(size(active)),active,prod(X.dim),1);
                    source = reshape(source,X.dim);
                    if isempty(Y)
                        source = subsasgn(source,I,[]);
                    else
                        source = subsasgn(source,I,0);
                    end
                    [dest,~,old] = find(source(:));
                    [r,c,v] = find(X.basis(old,2:end));
                    coeff = sparse(dest(r),c,v,numel(constant),numel(X.lmi_variables));
                    y.basis = [constant(:) coeff];
                    y.dim = size(constant);
                end
                y.conicinfo = [0 0];
                y = clean(y);
                return

            case 3
                z = X;
                
                x_lmi_variables = X.lmi_variables;
                y_lmi_variables = Y.lmi_variables;
                
                                
                % In a first run, we fix the constant term and null terms in the X basis
                lmi_variables = [];
                nx = X.dim(1);
                mx = X.dim(2);
                ny = Y.dim(1);
                my = Y.dim(2);
                
                if mx==1 && my==1 && numel(I.subs)==1 && isnumeric(I.subs{1})
                    ind = I.subs{1}(:);
                    if (ny==1 || ny==numel(ind)) && all(ind<=nx) && numel(unique(ind))==numel(ind)
                        [known,columns] = ismember(y_lmi_variables,x_lmi_variables);
                        if all(known)
                            % No new variables or rows. Copy the full affine
                            % expression to each destination for a scalar RHS.
                            y = X;
                            y.basis(ind,:) = 0;
                            if ny==1
                                y.basis(ind,[1 1+columns]) = Y.basis(ones(numel(ind),1),:);
                            else
                                y.basis(ind,[1 1+columns]) = Y.basis;
                            end
                            y.conicinfo = [0 0];
                            y = clean(y);
                            return
                        end
                    end
                end
               
                subX = subsasgn(reshape(X.basis(:,1),nx,mx),I,reshape(Y.basis(:,1),ny,my));
                [newnx, newmx] = size(subX);
                                              
                j = 1;
                
                yz = reshape(1:ny*my,ny,my);
                subX2 = subsasgn(reshape(zeros(nx*mx,1),nx,mx),I,yz);
                subX2 = subX2(:);
                [ix,jx,sx] = find(subX2);
                yz = 0*reshape(Y.basis(:,1),ny,my);                               
                lmi_variables = zeros(1,length(x_lmi_variables));
                
                A = reshape(1:nx*mx,nx,mx);
                B = reshape(1:newnx*newmx,newnx,newmx);
                
                rm = B(1:nx,1:mx);rm = rm(:);
                [iix,jjx,ssx] = find(X.basis(:,2:end));
                z.basis = [subX(:) sparse(rm(iix),jjx,ssx,newnx*newmx,size(X.basis,2)-1)];
                z.basis(ix,2:end) = 0;
                                               
                keep = find(any(z.basis(:,2:end),1));
                z.basis = z.basis(:,[1 1+keep]);
                lmi_variables2 = x_lmi_variables(keep);

                z.lmi_variables = lmi_variables2;
                lmi_variables = lmi_variables2;
                
                all_lmi_variables = union(lmi_variables,y_lmi_variables);
                in_z = ismembcYALMIP(all_lmi_variables,lmi_variables);
                in_y = ismembcYALMIP(all_lmi_variables,y_lmi_variables);
                z_ind = 2;
                y_ind = 2;
                basis = spalloc(size(z.basis,1),1+length(all_lmi_variables),0);
                basis(:,1) = z.basis(:,1);
                nz = size(subX,1);
                mz = size(subX,2);
                template = full(0*reshape(X.basis(:,1),nx,mx));
                in_yin_z = 2*in_y + in_z;
                if all(in_yin_z<3)
                    case1 = find(in_yin_z==1);
                    if ~isempty(case1)
                        basis(:,case1+1) = z.basis(:,2:1+length(case1));                        
                        in_yin_z(case1) = 0;
                    end
                end
                    % Let's identify the indices at which we need to intervene
                    case1 = find(in_yin_z==1);
                    checkI = union(find(in_yin_z >= 2), setdiff(case1,case1+1));
                    if size(checkI,1) > size(checkI,2)
                        % Sometimes the in_yin_z vector is vertical (not
                        % always though), so we make sure that checkI, on
                        % which we'll iterate, is horizontal.
                        checkI = checkI';
                    end
                    for i = checkI
                        switch in_yin_z(i)
                            case 1
                                % We look for the end of the block of ones
                                % starting at i
                                iend = i + find([in_yin_z(i+1:end) 0] ~= 1, 1, 'first')-1;
                                basis(:,i+1:iend+1) = z.basis(:,z_ind:z_ind+(iend-i));z_ind = z_ind+(iend-i)+1;
                        case 2                          
                            temp = sparse(subsasgn(template,I,full(reshape(Y.basis(:,y_ind),ny,my))));
                            basis(:,i+1) = temp(:);
                            y_ind = y_ind+1;
                        case 3
                            Z1 = z.basis(:,z_ind);
                            Z4 = Y.basis(:,y_ind);
                            Z3 = reshape(Z4,ny,my);
                            Z2 = sparse(subsasgn(0*reshape(full(X.basis(:,1)),nx,mx),I,Z3));
                            temp = reshape(Z1,nz,mz)+Z2;                            
                            basis(:,i+1) = temp(:);
                            z_ind = z_ind+1;
                            y_ind = y_ind+1;
                        otherwise
                    end 
                end;
                z.dim(1) = nz;
                z.dim(2) = mz;
                z.basis = basis;
                z.lmi_variables = all_lmi_variables(:)';
                y = z;
                % Reset info about conic terms
                y.conicinfo = [0 0];
                y.extra.opname = '';
            otherwise
        end
    else
        error('Reference type not supported');
    end
    
catch
    error(lasterr)
end
