function y = times(X,Y)
%TIMES (overloaded)

% Reuse the operand sizes for both N-D expansion and the matrix check.
sx = size(X);
sy = size(Y);
if numel(sx)>2 || numel(sy)>2
    [X,Y,dim] = expandNDElements(X,Y);
    y = reshape(X .* Y,dim);
    return
elseif sx(1)*sx(2)~=1 && sy(1)*sy(2)~=1 && (sx(1)~=sy(1) || sx(2)~=sy(2))
    error('Matrix dimensions must agree.')
end

% Convert block objects
if isa(X,'blkvar')
    X = sdpvar(X);
end

if isa(Y,'blkvar')
    Y = sdpvar(Y);
end

if isnumeric(X)
    if any(isnan(X(:)))
        disp('You have NaNs in model (<a href="yalmip.github.io/naninmodel">learn to debug</a>)')
        error('Multiplying NaN with an SDPVAR makes no sense.');
    end
end
if isnumeric(Y)
    if any(isnan(Y(:)))
        disp('You have NaNs in model (<a href="yalmip.github.io/naninmodel">learn to debug</a>)')
        error('Multiplying NaN with an SDPVAR makes no sense.');
    end
end

if isempty(X)
    YY = full(reshape(Y.basis(:,1),Y.dim(1),Y.dim(2)));
    y = X.*YY;
    return
elseif isempty(Y)
    XX = full(reshape(X.basis(:,1),X.dim(1),X.dim(2)));
    y = XX.*Y;
    return
end

if (isa(X,'sdpvar') && isa(Y,'sdpvar'))
    if (X.typeflag==5) && (Y.typeflag==5)
        error('Product of norms not allowed');
    end
    
    if numel(X)==1 && numel(Y) > 1
        X = repmat(X,size(Y));
    elseif numel(Y)==1 && numel(X) > 1
        Y = repmat(Y,size(X));
    end
  
    try
        
        y = check_for_special_case(Y,X);
        if ~isempty(y)
            return
        end
        
        % Check for the case x.*y where x and y are unit variables
        [mt,~,hashedMT,hash] = yalmip('monomtable');
        if length(X.lmi_variables)==numel(X) 
            if length(Y.lmi_variables) == numel(Y) 
                if numel(X)==numel(Y)
                    
                    % This looks promising. write as (x0+X)*(y0+Y)
                    X0 = reshape(X.basis(:,1),X.dim);
                    Y0 = reshape(Y.basis(:,1),Y.dim);
                    Xsave = X;
                    Ysave = Y;
                    X.basis(:,1)=0;
                    Y.basis(:,1)=0;
                                          
                    if nnz(X.basis)==numel(X)
                        if nnz(Y.basis)==numel(Y)
                            D = [spalloc(numel(Y),1,0) speye(numel(Y))];
                            if isequal(X.basis,D)
                                if isequal(Y.basis,D)
                                    generated_monoms = mt(X.lmi_variables,:) + mt(Y.lmi_variables,:);
                                    generated_hash = generated_monoms*hash;
                                    Z = X;
                                    if all(generated_hash) && all(diff(sort([generated_hash;hashedMT])))
                                        % Every row is nonconstant and new.
                                        keep = 1:numel(X);
                                        Z.lmi_variables = size(mt,1)+keep;
                                    else
                                        [ids,keep] = matchMonomialRows(mt,hashedMT,generated_monoms,generated_hash);
                                        % ID zero denotes the constant column. Several
                                        % entries can also refer to the same product.
                                        [vars,~,col] = unique([0 ids]);
                                        Z.lmi_variables = vars(2:end);
                                        Z.basis = sparse(1:numel(X),col(2:end),1,numel(X),numel(vars));
                                    end
                                    if ~isempty(keep)
                                        mt = [mt;generated_monoms(keep,:)];
                                        yalmip('setmonomtable',mt,[],[hashedMT;generated_hash(keep)],hash);
                                    end
                                    Z.conicinfo = [0 0];
                                    Z.extra.opname = '';
                                    if isempty(Z.lmi_variables)
                                        Z = ones(X.dim);
                                    end
                                    y = clean(Z + X0.*Y0 + X0.*Y + X.*Y0);
                                    return
                                end
                            end
                        end
                    end
                end
                X = Xsave;
                Y = Ysave;
            end
        end
        
        
        x_isscalar =  (X.dim(1)*X.dim(2)==1);
        y_isscalar =  (Y.dim(1)*Y.dim(2)==1);

        all_lmi_variables = uniquestripped([X.lmi_variables Y.lmi_variables]);
        Z = X;Z.dim(1) = 1;Z.dim(2) = 1;Z.lmi_variables = all_lmi_variables;Z.basis = [];

        % Awkward code due to bug in ML6.5
        Xbase = reshape(X.basis(:,1),X.dim(1),X.dim(2));
        Ybase = reshape(Y.basis(:,1),Y.dim(1),Y.dim(2));
        if x_isscalar
            Xbase = sparse(full(Xbase));
        end
        if y_isscalar
            Ybase = sparse(full(Ybase));
        end


        index_Y = zeros(length(all_lmi_variables),1);
        index_X = zeros(length(all_lmi_variables),1);
        for j = 1:length(all_lmi_variables)
            indexy = find(all_lmi_variables(j)==Y.lmi_variables);
            indexx = find(all_lmi_variables(j)==X.lmi_variables);
            if ~isempty(indexy)
                index_Y(j) = indexy;
            end
            if ~isempty(indexx)
                index_X(j) = indexx;
            end
        end

        ny = Y.dim(1);
        my = Y.dim(2);
        nx = X.dim(1);
        mx = X.dim(2);

        % Linear terms
        base = Xbase.*Ybase;
        Z.basis = base(:);
        x_base_not_zero = nnz(Xbase)>0;
        y_base_not_zero = nnz(Ybase)>0;
        for i = 1:length(all_lmi_variables)
            base = 0;
            if index_Y(i) && x_base_not_zero
                base = Xbase.*getbasematrixwithoutcheck(Y,index_Y(i));
            end
            if index_X(i) && y_base_not_zero
                base = base + getbasematrixwithoutcheck(X,index_X(i)).*Ybase;
            end
            Z.basis(:,i+1) = base(:);
        end

        % Nonlinear terms
        i = i+1;
        initialRows = size(mt,1);
        local_mt = mt(all_lmi_variables,:);
        theyvars = find(index_Y);
        thexvars = find(index_X);

        for ix = thexvars(:)'

            %            if mx==1
            Xibase = X.basis(:,1+index_X(ix));
            %           else
            %              Xibase = reshape(X.basis(:,1+index_X(ix)),nx,mx);
            %         end
            mt_x = local_mt(ix,:);

            y_basis = Y.basis(:,1+index_Y(theyvars));
            x_basis = repmat(Xibase,1,length(theyvars(:)'));
            if y_isscalar && ~x_isscalar
                y_basis = repmat(y_basis,nx*mx,1);
            elseif  x_isscalar && ~y_isscalar
                x_basis = repmat(x_basis,ny*my,1);
            end
            allBase = x_basis.*y_basis;
            % Only visit columns with a nonzero product. Small coefficients
            % can still contribute arbitrarily much for large inputs.
            for j = find(any(allBase,1))
                prodbase = allBase(:,j);
                powers = mt_x + local_mt(theyvars(j),:);
                if nnz(powers)==0
                    Z.basis(:,1) = Z.basis(:,1) + prodbase;
                else
                    new_hash = powers*hash;
                    [before,keep] = matchMonomialRows(mt,hashedMT,powers,new_hash);
                    if ~isempty(keep)
                        mt = [mt;powers];
                        hashedMT(end+1,1) = new_hash;
                    end
                    Z.lmi_variables(end+1) = before;
                    Z.basis(:,i+1) = prodbase;
                    i = i+1;
                end
            end
        end

        % Sort variable IDs and merge repeated monomials.
        if any(diff(Z.lmi_variables)<0)
            [i,j]=sort(Z.lmi_variables);
            Z.lmi_variables = Z.lmi_variables(j);
            Z.basis(:,2:end) = Z.basis(:,j+1);
        end

        % FIX : Speed up
        if length(Z.lmi_variables) ~=length(unique(Z.lmi_variables))
            un_Z_vars = unique(Z.lmi_variables);
            newZbase = Z.basis(:,1);
            for i = 1:length(un_Z_vars)
                newZbase = [newZbase sum(Z.basis(:,find(un_Z_vars(i)==Z.lmi_variables)+1),2)];
            end
            Z.basis = newZbase;
            Z.lmi_variables = un_Z_vars;
        end

        if size(mt,1)>initialRows
            yalmip('setmonomtable',mt,[],hashedMT,hash);
        end

        if ~(x_isscalar || y_isscalar)
            Z.dim(1) = X.dim(1);
            Z.dim(2) = Y.dim(2);
        else
            Z.dim(1) = max(X.dim(1),Y.dim(1));
            Z.dim(2) = max(X.dim(2),Y.dim(2));
        end
    catch
        error(lasterr)
    end
    % Reset info about conic terms
    Z.conicinfo = [0 0];
    Z.extra.opname='';    
    y = clean(Z);
    return
end

if isa(X,'sdpvar')
    Z = X;
    X = Y;
    Y = Z;
end

y = Y;
if prod(Y.dim)==1
    y.basis = X(:)*(y.basis);
    y.dim = size(X);
    % Might be an nd-array
    y.dim = [numel(X) 1];  
else 
    y.basis = [(Y.basis.')*diag(sparse(X(:)))].';
end

% Reset info about conic terms
y.conicinfo = [0 0];
y.extra.opname='';
y = clean(y);
if numel(y)==numel(X)
    y = reshape(y,size(X));
else
    y = reshape(y,size(Y));
end


function y = check_for_special_case(Y,X);
y = [];

if (min(size(X))>1) || (min(size(Y))>1)
    return
end

if ~all(size(Y)==size(X))
    return
end

% getarguments returns the operators in variable order. It does not
% include the offset, coefficients or permutation in the expression Y.
if numel(Y.lmi_variables) ~= numel(Y) || isempty(yalmip('extvariables')) || ...
        ~isequal(Y.basis,[sparse(numel(Y),1) speye(numel(Y))])
    return
end

entropies = zeros(length(Y),1);
if is(X,'linear')
    argst = yalmip('getarguments',Y);
    if length(argst)~=length(X)
        return
    end
    if length(argst) == 1
        args{1} = argst;
    else
        args = argst;
    end
    for i = 1:length(args)
        if isempty(args{i})
            return
        end
        if isequal(args{i}.fcn,'log')
            S(1).subs={i};
            S(1).type='()';
            Z = subsref(X,S);
            if isequal(Z.basis,args{i}.arg{1}.basis)
                if isequal(Z.lmi_variables,args{i}.arg{1}.lmi_variables)
                    entropies(i) = 1;
                end
            end
        end
    end
end
if all(entropies)
    y = -ventropy(X);
end


