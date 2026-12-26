function Z = mtimes(X,Y)

% Cannot use isa here since blkvar is marked as sdpvar
X_class = class(X);
Y_class = class(Y);
X_is_spdvar = strcmp(X_class,'sdpvar');
Y_is_spdvar = strcmp(Y_class,'sdpvar');

% A scalar SDPVAR can appear on either side of an N-D array.
if (~X_is_spdvar && ndims(X)>2) || (~Y_is_spdvar && ndims(Y)>2)
    if numel(X)~=1 && numel(Y)~=1
        error('Only scalar multiplication allowed on nD objects');
    end
    Z = X.*Y;
    return
end

% Convert block objects
if ~X_is_spdvar
    if isa(X,'blkvar')
        X = sdpvar(X);
        X_is_spdvar = isa(X,'sdpvar');
    end
end

if ~Y_is_spdvar
    if isa(Y,'blkvar')
        Y = sdpvar(Y);
        Y_is_spdvar = isa(Y,'sdpvar');
    end
end

% Lame special cases, make sure to reurn
% empty matrices in the sense that the
% used MATLAB version
if isempty(X)
    YY = full(reshape(Y.basis(:,1),Y.dim(1),Y.dim(2)));
    Z = X*YY;
    return
elseif isempty(Y)
    XX = full(reshape(X.basis(:,1),X.dim(1),X.dim(2)));
    Z = XX*Y;
    return
end

% Optimized calls in different order?
if X_is_spdvar && Y_is_spdvar
    manytimesfew = length(X.lmi_variables) > 5*length(Y.lmi_variables);
    if manytimesfew
        Z = (Y'*X')'; % Optimized for this order (few variables * many variables)
        return
    end
end

if ~X_is_spdvar
    if any(isnan(X(:)))
        disp('You have NaNs in model (<a href="yalmip.github.io/naninmodel">learn to debug</a>)')
        error('Multiplying NaN with an SDPVAR makes no sense.');
    end
end
if ~Y_is_spdvar
    if any(isnan(Y(:)))
        disp('You have NaNs in model (<a href="yalmip.github.io/naninmodel">learn to debug</a>)')
        error('Multiplying NaN with an SDPVAR makes no sense.');       
    end
end

% Different code for
% 1 : SDPVAR * DOUBLE
% 2 : DOUBLE * SDPVAR
% 3 : SDPVAR * SDPVAR
switch 2*X_is_spdvar+Y_is_spdvar
    case 3        
        try
            % Check for some standard stuff we want to intervene
            % a*log(a) converts to -entropy(a)
            % Perspective products need sign information from the model.
            if islogorexp(Y)
                Z = check_for_special_case(Y,X);
                if ~isempty(Z)
                    return
                end
            elseif islogorexp(X)
                Z = check_for_special_case(X,Y);
                if ~isempty(Z)
                    return
                end
            end

            ny = Y.dim(1);
            my = Y.dim(2);
            nx = X.dim(1);
            mx = X.dim(2);
            
            x_isscalar =  nx*mx==1;
            y_isscalar =  ny*my==1;

            [mt,oldvariabletype,mt_hash,hash] = yalmip('monomtable');

            % Super-special hack to speed up QP formulations
            % Requires that the involved variables never have been used
            % before in a nonlinear expression. By exploiting this fact, we
            % can avoid using findhash, which typically is the bottle-neck.
            if (mx == ny) && (nx == 1) && (my == 1) && isequal(X.lmi_variables,Y.lmi_variables)
                % Looks like w'Qw or similiar
                % Check that no nonlinear have been defined before, and that
                % the arguments are linear.
                if all(oldvariabletype(X.lmi_variables)==0) && nnz(mt(find(oldvariabletype),X.lmi_variables)) == 0                    
                    Z = super_fast_quadratic_multiplication(X,Y,mt,oldvariabletype,mt_hash,hash);
                    return
                end
            end

            % Are the involved variables disjoint
            if X.lmi_variables(end) < Y.lmi_variables(1)
                disconnected = 1;
            elseif Y.lmi_variables(end) < X.lmi_variables(1)
                disconnected = 2;
            elseif isequal(Y.lmi_variables,X.lmi_variables)
                disconnected = -1; % Same 
            else
                disconnected = 0;  % Tangled up
            end
            
            % Optimized unique
            switch disconnected
                case -1
                    all_lmi_variables = [X.lmi_variables];
                case 1
                    all_lmi_variables = [X.lmi_variables Y.lmi_variables];
                case 2
                    all_lmi_variables = [Y.lmi_variables X.lmi_variables];
                otherwise
                    all_lmi_variables = uniquestripped([X.lmi_variables Y.lmi_variables]);
            end

            % Create clean SDPVAR object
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
           
            switch disconnected
                case -1
                    index_X = [ones(1,length(X.lmi_variables))];
                    index_Y = index_X;
                case 1
                    oX = ones(1,length(X.lmi_variables));
                    oY = ones(1,length(Y.lmi_variables));
                    index_X = [oX 0*oY];
                    index_Y = [oX*0 oY];
                case 2
                    index_X = [zeros(1,length(Y.lmi_variables)) ones(1,length(X.lmi_variables))];
                    index_Y = [ones(1,length(Y.lmi_variables)) zeros(1,length(X.lmi_variables))];
                otherwise
                    index_X = double(ismembcYALMIP(all_lmi_variables,X.lmi_variables));
                    index_Y = double(ismembcYALMIP(all_lmi_variables,Y.lmi_variables));
            end
            
            iX=find(index_X);
            iY=find(index_Y);
            index_X(iX)=1:length(iX);index_X=index_X(:);
            index_Y(iY)=1:length(iY);index_Y=index_Y(:);

            % Pre-calc identity (used a lot
            speyemy = sparse(1:my,1:my,1,my,my);

            % Linear terms
            inner_vector_product = (nx==1 && my==1 && (mx == ny));
            if inner_vector_product
                base1=Xbase*Y.basis;base1=base1(2:end);
                base2=Ybase.'*X.basis;base2=base2(2:end);
                [i1,j1,k1]=find(base1);
                [i2,j2,k2]=find(base2);
                base1 = sparse(i1,iY(j1),k1,1,length(all_lmi_variables));
                base2 = sparse(i2,iX(j2),k2,1,length(all_lmi_variables));
                Z.basis = [Xbase*Ybase base1+base2];
            else
                base0 = Xbase*Ybase;
                if x_isscalar
                    base1 = Xbase*Y.basis(:,2:end);
                    base2 = Ybase(:)*X.basis(:,2:end);
                elseif y_isscalar
                    base1 = Xbase(:)*Y.basis;base1=base1(:,2:end);
                    base2 = X.basis*Ybase;base2=base2(:,2:end);
                else
                    base1 = kron(speyemy,Xbase)*Y.basis(:,2:end);
                    base2 = kron(Ybase.',speye(nx))*X.basis(:,2:end);
                end
                [i1,j1,k1]=find(base1);
                [i2,j2,k2]=find(base2);
                base1 = sparse(i1,iY(j1),k1,size(base0(:),1),length(all_lmi_variables));
                base2 = sparse(i2,iX(j2),k2,size(base0(:),1),length(all_lmi_variables));
                Z.basis = [base0(:) base1+base2];
            end

            % Assemble all nonzero coefficient columns first. This lets us
            % match exponent rows in one batch, including repeated products
            % and cancellations such as x*(1/x).
            YB = Y.basis(:,2:end);
            if inner_vector_product
                % Each entry is the coefficient of one pair of variables.
                % Use the nonconjugating transpose for complex expressions.
                [iy,ix,values] = find(YB.'*X.basis(:,2:end));
                prodbase = sparse(values(:).');
            else
                coeffs = cell(1,length(X.lmi_variables));
                pairs = cell(size(coeffs));
                for k = 1:length(X.lmi_variables)
                    A = X.basis(:,k+1);
                    if ~x_isscalar && ~y_isscalar
                        A = kron(speyemy,reshape(A,nx,mx));
                    end
                    B = A*YB;
                    % Even tiny coefficients can matter for scaled inputs.
                    columns = find(any(B,1));
                    if ~isempty(columns)
                        coeffs{k} = B(:,columns);
                        pairs{k} = [repmat(k,1,numel(columns));columns(:).'];
                    end
                end
                prodbase = [coeffs{:}];
                pairs = [pairs{:}];
                if ~isempty(pairs)
                    ix = pairs(1,:);
                    iy = pairs(2,:);
                end
            end

            if ~isempty(prodbase)
                powers = mt(X.lmi_variables(ix),:) + mt(Y.lmi_variables(iy),:);
                keys = powers*hash;
                [ids,keep] = matchMonomialRows(mt,mt_hash,powers,keys);
                if ~isempty(keep)
                    added = powers(keep,:);
                    yalmip('setmonomtable',[mt;added],[oldvariabletype newvariabletypegen(added)],...
                        [mt_hash;keys(keep)],hash);
                end
                constant = ids==0;
                if any(constant)
                    Z.basis(:,1) = Z.basis(:,1) + sum(prodbase(:,constant),2);
                    prodbase = prodbase(:,~constant);
                    ids = ids(~constant);
                end
                Z.basis = [Z.basis prodbase];
                Z.lmi_variables = [Z.lmi_variables ids];
                Z = fix_variable_order(Z);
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
        Z.extra.createTime = definecreationtime;
        Z = clean(Z);
    

    case 2

        n_X = X.dim(1);
        m_X = X.dim(2);
        [n_Y,m_Y] = size(Y);

        x_isscalar =  (n_X*m_X==1);
        y_isscalar =  (n_Y*m_Y==1);

        if ~x_isscalar
            if ((m_X~= n_Y && ~y_isscalar))
                error('Inner matrix dimensions must agree.')
            end
        end

        n = n_X;
        m = m_Y;
        Z = X;

        if x_isscalar
            if y_isscalar
                if Y==0
                    Z = 0;
                    return
                elseif Y==1
                    return
                else
                    Z.basis = Z.basis*Y;
                    % Reset info about conic terms
                    Z.conicinfo = [0 0];
                    if ~isempty(Z.extra.opname)
                        if isempty(strfind(Z.extra.opname,'scaled'))
                            Z.extra.opname = ['scaled ' Z.extra.opname];
                        end
                    end                    
                    return
                end
            else
                if isa(Y,'uint8') || isa(Y,'uint16') || isa(Y,'uint32') || isa(Y,'uint64')
                    Y = double(Y);
                end                
                Z.dim(1) = n_Y;
                Z.dim(2) = m_Y;
                Z.basis = kron(Z.basis,Y(:));
                Z.conicinfo = [0 0];
                Z.extra.opname='';                                
                Z = clean(Z);
                if length(size(Y))>2
                    Z = reshape(reshape(Z,[],1),size(Y));
                end
                return
            end
        elseif y_isscalar
            if isa(Y,'uint8') || isa(Y,'uint16') || isa(Y,'uint32') || isa(Y,'uint64')
                Y = double(Y);
            end
            Z.dim(1) = n_X;
            Z.dim(2) = m_X;
            Z.basis = Z.basis*Y;
            Z.conicinfo = [0 0];
            Z.extra.opname='';
            Z.extra.createTime = definecreationtime;                        
            Z = clean(Z);          
            return
        end

        Z.dim(1) = n;
        Z.dim(2) = m;
        if (n_X==1) && is(X,'lpcone') && (n_Y == m_Y) && (size(X.basis,1)==size(X.basis,2-1)) && isequal(X.basis*[0 1:size(X.basis,2)-1]',(1:size(X.basis,2)-1)')
            % special case to speed up x'*Q, Q square. typically
            % encountered in large-scale QPs
            Z.basis = [X.basis(:,1) Y.'];
        else
            if isa(Y,'uint8') || isa(Y,'uint16') || isa(Y,'uint32') || isa(Y,'uint64')
                Y = double(Y);
            end
            Z.basis = kron(Y.',speye(n_X))*X.basis;
        end
        Z.conicinfo = [0 0];
        Z.extra.opname='';
        Z.extra.createTime = definecreationtime;        
        Z = clean(Z);

    case 1

        n_Y = Y.dim(1);
        m_Y = Y.dim(2);
        [n_X,m_X] = size(X);

        x_isscalar =  (n_X*m_X==1);
        y_isscalar =  (n_Y*m_Y==1);

        if ~x_isscalar
            if ((m_X~= n_Y && ~y_isscalar))
                error('Inner matrix dimensions must agree.')
            end
        end

        n = n_X;
        m = m_Y;
        Z = Y;

        % Special cases
        if x_isscalar
            if y_isscalar
                if X==0
                    Z = 0;
                    return
                elseif X==1
                    return
                else
                    Z.basis = Z.basis*X;
                    Z.conicinfo = [0 0];
                    if ~isempty(Z.extra.opname)
                        if isempty(strfind(Z.extra.opname,'scaled'))
                            Z.extra.opname = ['scaled ' Z.extra.opname];
                        end
                    end
                    return
                end
            else               
                try
                    Z.basis = X*Z.basis;
                catch
                    % This works better when low on memory in some cases
                    [i,j,k] = find(Y.basis);
                    Z.basis = sparse(i,j,X*k,size(Y.basis,1),size(Y.basis,2));
                end
                Z.conicinfo = [0 0];
                Z.extra.opname='';
                Z.extra.createTime = definecreationtime;                
                if X==0
                    Z = clean(Z);
                end
                return
            end
        elseif y_isscalar
            Z.dim(1) = n_X;
            Z.dim(2) = m_X;
            Z.basis = X(:)*Y.basis;
            Z.conicinfo = [0 0];
            Z.extra.createTime = definecreationtime;                        
            Z = clean(Z);
            if length(size(X))>2
                Z = reshape(reshape(Z,[],1),size(X));
            end
            return
        end

        if m_Y==1
            if issparse(X)
                Z.basis = X*Y.basis;
            else
                if (size(X,1) > 100000) && isdiagonal(X)
                    try
                        Z.basis = bsxfun(@times,Y.basis,sparse(diag(X)));
                    catch
                        Z.basis = sparse(X)*Y.basis;
                    end
                else
                    Z.basis = sparse(X)*Y.basis;
                end
            end
        else
            try
                if isa(X,'uint8') || isa(X,'uint16') || isa(X,'uint32') || isa(X,'uint64')
                    X = double(X);
                end
                speyemy = speye(m_Y);
                kronX = kron(speyemy,X);
                Z.basis = kronX*Y.basis;
            catch
                disp('Multiplication of SDPVAR object caused memory error');
                disp('Continuing using unvectorized version which is extremely slow');
                Z.basis = [];
                if isa(X,'uint8') || isa(X,'uint16') || isa(X,'uint32') || isa(X,'uint64')
                    X = double(X);
                end
                for i = 1:size(Y.basis,2);
                    dummy = X*reshape(Y.basis(:,i),Y.dim(1),Y.dim(2));
                    Z.basis = [Z.basis dummy(:)];
                end
            end
        end
        Z.dim(1) = n;
        Z.dim(2) = m;
        Z.conicinfo = [0 0];
        Z.extra.opname='';
        Z.extra.createTime = definecreationtime;        
        Z = clean(Z);

    otherwise
        error('Logical error in mtimes. Report bug')
end



function Z=clean(X)
temp = any(X.basis,1);
temp = temp(2:end);
index = find(temp);
if ~isempty(index)
    Z = X;
    if length(index)~=length(Z.lmi_variables)
        Z.basis = Z.basis(:,[1 1+index]);
        Z.lmi_variables = Z.lmi_variables(index);
    end
else
    Z = full(reshape(X.basis(:,1),X.dim(1),X.dim(2)));
end



function Z = fix_variable_order(Z)
% Fucked up order (lmi_variables should be sorted)
if any(diff(Z.lmi_variables)<0)
    [i,j]=sort(Z.lmi_variables);
    Z.basis = [Z.basis(1:end,1) Z.basis(:,j+1)];
    Z.lmi_variables = Z.lmi_variables(j);
end

[un_Z_vars2] = uniquestripped(Z.lmi_variables);
if length(un_Z_vars2) < length(Z.lmi_variables)
    [un_Z_vars,hh,jj] = unique(Z.lmi_variables);
    if length(Z.lmi_variables) ~=length(un_Z_vars)
        Z.basis = Z.basis*sparse([1 1+jj(:)'],[1 1+(1:length(jj))],ones(1,1+length(jj)))';
        Z.lmi_variables = un_Z_vars;
    end
end

function Z = super_fast_quadratic_multiplication(X,Y,mt,oldvariabletype,mt_hash,hash);

% There are no earlier nonlinear monomials involving these variables.
% Combine symmetric terms before creating any new variables. A sparse
% quadratic should only register its nonzero coefficients.
Q = X.basis(:,2:end).'*Y.basis(:,2:end);
[row,col,q] = find(tril(Q) + triu(Q,1).');
linear = X.basis(:,1).'*Y.basis(:,2:end) + Y.basis(:,1).'*X.basis(:,2:end);
constant = X.basis(:,1).'*Y.basis(:,1);
if isempty(q) && ~nnz(linear)
    Z = full(constant);
    return
end
if ~isempty(q)
    added = mt(X.lmi_variables(row),:) + mt(X.lmi_variables(col),:);
    types = 1 + (row(:)==col(:)).';
    yalmip('setmonomtable',[mt;added],[oldvariabletype types],[mt_hash;added*hash],hash);
end
Z = X;
used = reshape(find(linear),1,[]);
Z.basis = [constant linear(:,used) sparse(q(:).')];
Z.lmi_variables = [X.lmi_variables(used) size(mt,1)+(1:numel(q))];
Z.dim = [1 1];
Z.conicinfo = [0 0];
Z.extra.opname='';

function Z = check_for_special_case(Y,X)
Z = [];
% Only a scalar multiple of a single operator without an additive
% constant can be folded into entropy or xexp.
if numel(X)~=1 || numel(Y)~=1 || size(Y.basis,2)~=2 || Y.basis(1)~=0
    return
end
op = yalmip('getarguments',Y);
if isempty(op) || ~isa(op.arg{1},'sdpvar')
    return
end
arg = op.arg{1};
if strcmp(op.fcn,'slog')
    % x*log(1+x) allows negative x. Only 1+x has a sign restriction.
    arg = 1+arg;
end
if ~isa(arg,'sdpvar') || numel(arg)~=1 || ~isreal(arg.basis) || ...
        ~isequal(X.lmi_variables,arg.lmi_variables)
    return
end

% Prove X = scale*arg using the full basis, including the constant.
% Even nearly equal ratios can change a product after cancellation.
scale = 1;
if ~isequal(X.basis,arg.basis)
    [~,pivot] = max(abs(arg.basis));
    scale = full(X.basis(pivot)/arg.basis(pivot));
    if ~isfinite(scale) || scale==0 || ~isequal(X.basis,scale*arg.basis)
        return
    end
end
k = full(Y.basis(2))*scale;
if ~isfinite(k) || k==0
    return
end
switch op.fcn
    case {'log','slog'}
        Z = -k*entropy(arg);
    case 'exp'
        Z = k*xexp(arg);
end


function yes = isdiagonal(X)
yes = 0;
if size(X,1) == size(X,2)
    [i,j] = find(X);
    if all(i==j)
        yes = 1;
    end
end

function yes = islogorexp(X)
name = X.extra.opname;
if isempty(name)
    yes = 0;
else
    yes = isequal(name,'log') || isequal(name,'slog') || isequal(name,'scaled log') || isequal(name,'scaled slog') || isequal(name,'exp') || isequal(name,'scaled exp');
end
