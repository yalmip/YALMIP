function F = nnz_internal(z,x,direction)

% For c+a*b with b binary, the indicator of a nonzero entry is itself
% affine in b. Evaluate it at both endpoints before applying any tolerance.
vars = getvariables(x);
if ~isempty(vars) && all(ismember(vars,yalmip('tempbinvariables')))
    B = getbase(x);
    c = B(:,1);
    A = B(:,2:end);
    S = spones(A);
    if all(sum(S,2)<=1)
        change = double(c+sum(A,2)~=0) - double(c~=0);
        F = (z == nnz(c) + (change'*S)*recover(vars));
        return
    end
end

% Scaling a discrete row by a positive constant preserves its support.
% Keep the continuous threshold only for rows without a known unit gap.
[x,discrete] = normalizeDiscreteRows(x);
switch direction
    case 0
        [nx,mx] = size(x);
        if issymmetric(x)
            d = binvar(nx,nx);  % d == 1 means x(i,j) can be non-zero
        else
            d = binvar(nx,mx,'full');
        end
        x = reshape(x,nx*mx,1);
        d = reshape(d,nx*mx,1);
        [M,m] = derivebounds(x);
        F = (m.*d <= x <= M.*d) + (z == sum(sum(d)));
        F = F + (0 <=z <= nx*mx);

    case 1
        [nx,mx] = size(x);
        if issymmetric(x)
            du = binvar(nx,nx);  % du == 1 means x(i,j) > 0
            dd = binvar(nx,nx);  % dd == 1 means x(i,j) < 0
        else
            du = binvar(nx,mx,'full');
            dd = binvar(nx,mx,'full');
        end
        x = reshape(x,nx*mx,1);
        du = reshape(du,nx*mx,1);
        dd = reshape(dd,nx*mx,1);
        [M,m] = derivebounds(x);
        known = nnz(m>0 | M<0);
        left = find(m<=0 & M>=0 & (m~=0 | M~=0));
        if isempty(left)
            F = (z == known);
            return
        end
        gap = 1e-3*ones(length(left),1);
        gap(discrete(left)) = 1;
        m = m(left);
        M = M(left);
        x = x(left);
        du = du(left);
        dd = dd(left);
        du(M<=0) = 0;
        dd(m>=0) = 0;
        % Each entry is zero, in [gap,M] or in [m,-gap].
        F = [du+dd <= 1, z == known+sum(du+dd), ...
            gap.*du+m.*dd <= x <= M.*du-gap.*dd];
end

