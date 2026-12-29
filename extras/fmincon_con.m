function [g,geq,dg,dgeq,xevaled] = fmincon_con(x,model,xevaled)

global sdpLayer

% Early bail for linear problems
g    = [];
geq  = [];
dg   = [];
dgeq = [];

% Nothing nonlinear, and no cones
if model.linearconstraints && ~anyCones(model.K)
    xevaled = [];
    return
end

% Compute all nonlinear variables
if nargin<3
    xevaled = model.callbackCache.evaluate(x,model);
end

% All simple scalar inequalities
if model.nonlinearinequalities
    g = full(model.Anonlinineq*xevaled(:)-model.bnonlinineq);    
end

% Append SOCP cones
if any(model.K.q)
    top = startofSOCPCone(model.K);
    z0 = model.F_struc*[1;xevaled];
    for i = 1:length(model.K.q)
        z = z0(top:top+model.K.q(i)-1);
        g = [g;coneNorm(z(2:end),model.F_struc,top)-z(1)];
        top = top + model.K.q(i);
    end
end

% Append EXP cones 
if any(model.K.e)
    top = startofEXPCone(model.K);
    % x3-x2*exp(x1/x2)>=0
    for i = 1:model.K.e        
        X = model.F_struc(top:top+2,:)*[1;xevaled];        
        g = [g;expConeViolation(X)];
        top = top + 3;          
    end
end

% Append POW cones 
if any(model.K.p)
    top = startofPOWCone(model.K);
    % x1^a x2^(1-a)>=norm(x(:end))
    for i = 1:length(model.K.p)
        n = model.K.p(i);
        alpha = model.F_struc(top+n-1,1);
        X = model.F_struc(top:top+n-2,:)*[1;xevaled];       
        % Nonnegative axes are imposed separately. Stay real at trial
        % points just outside that domain.
        r = max(0,X(1))^alpha*max(0,X(2))^(1-alpha)-norm(full(X(3:end)));
        g = [g;-r];
        top = top + n;          
    end
end

% Append SDP cones (eigenvalues)
if any(model.K.s)
    top = startofSDPCone(model.K);
    invariantSpectralAlgorithm = isInvariantSpectralAlgorithm(model.options.slayer.algorithm);
    spectra = cell(length(model.K.s),2);
    for i = 1:length(model.K.s)
        n = model.K.s(i);
        X = model.F_struc(top:top+n^2-1,:)*[1;xevaled];
        X = full(reshape(X,n,n));
        if invariantSpectralAlgorithm
            blockg = sdpLayerProjectorOracle(X,[],model.options.slayer.algorithm,sdpLayer.n(i),model.options.slayer.clustertol,model.options.slayer.p);
            g = [g;blockg];
        else
            % Values and gradients must refer to the same eigensystem.
            [spectra{i,1},D] = eig(X);
            eigenvalues = diag(D);
            spectra{i,2} = eigenvalues;
            if strcmpi(model.options.slayer.algorithm,'convex') || isequal(model.options.slayer.algorithm,1)
                eigenvalues = cumsum(eigenvalues);
            end
            % Keep eigenvalue order for both value and Jacobian calls.
            g = [g;-eigenvalues(1:sdpLayer.n(i))];
        end
        top = top + n^2;
    end
end

% Create all nonlinear equalities
if model.nonlinearequalities
    geq = full(model.Anonlineq*xevaled(:)-model.bnonlineq);
end

% Now Jacobians...
if nargout<=2 || ~model.derivative_available
    return
elseif isempty(model.evalMap) && (model.nonlinearinequalities==0) && (model.nonlinearequalities==0) && (model.nonlinearcones==0) && anyCones(model.K)
    % Linear SOCP
    dg_SOCP = computeSOCPDeriv(model,xevaled);
    % Linear EXP
    dg_EXP = computeEXPDeriv(model,xevaled);
    % Linear POW
    dg_POW = computePOWDeriv(model,xevaled);
    dg = [dg_SOCP;dg_EXP;dg_POW];
    if any(model.K.s)
        dg_SDP = computeSDPDeriv(model,xevaled,1,spectra);
        dg = [dg;dg_SDP(:,model.linearindicies)];
    end
    
elseif isempty(model.evalMap) & (model.nonlinearinequalities || model.nonlinearequalities || model.nonlinearcones) 
    % Nonlinear terms in constraints so jacobian stuff needed
    % however, there are only monomials, which is exploited
    newdxx = computeMonomialVariableJacobian(model,x);
        
    if ~isempty(model.Anonlineq)      
        dgeq = model.Anonlineq*newdxx; 
    end
    if ~isempty(model.Anonlinineq)
        dg = model.Anonlinineq*newdxx;                
    end    
    if any(model.K.q)
        dg = [dg;computeSOCPDeriv(model,xevaled,newdxx)];
    end  
    if any(model.K.e)
        dg = [dg;computeEXPDeriv(model,xevaled,newdxx)];
    end 
    if any(model.K.p)
        dg = [dg;computePOWDeriv(model,xevaled,newdxx)];
    end      
    if any(model.K.s)
        dg_SDP = computeSDPDeriv(model,xevaled,newdxx,spectra);
        dg = [dg;dg_SDP]; 
    end
else  
    % Completely general case with monomials and functions
    requested = model.fastdiff.requested;
    dx = apply_recursive_differentiation(model,xevaled,requested,model.Crecursivederivativeprecompute);        
    if ~isempty(model.Anonlineq)
        dgeq = [model.Anonlineq*dx];  
    end
    if ~isempty(model.Anonlinineq)
        dg = [model.Anonlinineq*dx];
    end        
    if any(model.K.q)
        dg = [dg;computeSOCPDeriv(model,xevaled,dx)];
    end    
    if any(model.K.e)
        dg = [dg;computeEXPDeriv(model,xevaled,dx)];
    end 
    if any(model.K.p)
        dg = [dg;computePOWDeriv(model,xevaled,dx)];
    end     
    if any(model.K.s)
        dg_SDP = computeSDPDeriv(model,xevaled,dx,spectra);
        dg = [dg;dg_SDP];
    end
end

% For performance reasons, we work with transpose
if model.nonlinearequalities
    dgeq = dgeq';
end
if model.nonlinearinequalities || anyCones(model.K)
    dg = dg';   
end

if model.options.debugplot && size(dg,1)==2
    clf;hold on
    x = sdpvar(2,1);grid on
    try
        plot([g + dg'*(x-xevaled(1:2))<=0,-3<=x<=3],x,'y',[],sdpsettings('plot.shade',.1))
    catch
    end
    e = sdisplay(g + dg'*(x-xevaled(1:2)));
    colors = {'red','blue','green','magenta'};
    for i = 1:length(g)
        s = replace(replace([e{i} '=0'],'x(1)','x'),'x(2)','y');
        if ismember('x',s) && ismember('y',s)
            l = ezplot(s);
            set(l,'color',colors{i});
        end
    end
    plot(xevaled(1),xevaled(2),'+b')
    drawnow;
    axis([-4 4 -4 4])
    1;
end

function [radius,direction] = coneNorm(v,F,top)
radius = norm(full(v));
scale = radius;
% A norm kink at the center of a ball can stall an interior-point line
% search. For a positive constant radius R, replace the norm inside R/2
% by ||v||^2/R + R/4. The value and slope match at R/2, and the original
% constraint and derivative are unchanged near and outside the boundary.
if nargin>1 && radius<F(top,1)/2 && ~nnz(F(top,2:end))
    scale = full(F(top,1))/2;
    radius = (scale + (radius/scale)*radius)/2;
end
if nargout>1
    direction = v(:);
    if scale>0
        direction = direction./scale;
    end
end

function conederiv = computeSOCPDeriv(model,z,dzdx)
conederiv = [];
if any(model.K.q)
    z = sparse(z(:));
    top = startofSOCPCone(model.K);
    for i = 1:length(model.K.q)
        n = model.K.q(i);
        block = model.F_struc(top:top+n-1,:);
        e = block(2:end,:)*[1;z];
        [~,direction] = coneNorm(e,block,1);
        temp = direction'*block(2:end,2:end)-block(1,2:end);
        if nargin == 2
            conederiv = [conederiv temp(model.linearindicies)'];
        else
            conederiv = [conederiv (temp*dzdx)'];
        end
        top = top + n;
    end
end
conederiv = conederiv';

function [g,gradient] = expConeViolation(x)
% The perspective is nonsmooth at zero scale. Use an active face of
% the closure for a finite search direction at and outside the boundary.
if x(2) <= 0
    [g,face] = max([x(1),-x(2),-x(3)]);
    if nargout > 1
        normals = diag([1 -1 -1]);
        gradient = normals(face,:);
    end
else
    ratio = x(1)/x(2);
    g = scaledExponential(x(2),ratio)-x(3);
    if nargout > 1
        e = exp(ratio);
        if ratio == -inf
            gradient = [0 0 -1];
        elseif ratio < log(realmin)
            gradient = [e scaledExponential(1-ratio,ratio) -1];
        else
            gradient = [e e*(1-ratio) -1];
        end
    end
end

function conederiv = computeEXPDeriv(model,z,dzdx)
conederiv = [];
z = sparse(z(:));
if any(model.K.e)
    top = startofEXPCone(model.K);
    for i = 1:model.K.e
        block = model.F_struc(top:top+2,:);
        [~,gradient] = expConeViolation(block*[1;z]);
        temp = gradient*block(:,2:end);
        if nargin == 2
            conederiv = [conederiv temp(model.linearindicies)'];
        else
            conederiv = [conederiv (temp*dzdx)'];
        end
        top = top + 3;
    end
end
conederiv = conederiv';

function conederiv = computePOWDeriv(model,z,dzdx)
conederiv = [];
if any(model.K.p)
    z = sparse(z(:));
    top = startofPOWCone(model.K);
    for i = 1:length(model.K.p)
        n = model.K.p(i);
        alpha = model.F_struc(top+n-1,1);
        block = model.F_struc(top:top+n-2,:);
        x = block*[1;z];
        % Test axes separately since even two positive values can
        % multiply to zero. At an axis use a finite search direction.
        if x(1) > 0 && x(2) > 0
            a = alpha*x(1)^(alpha-1)*x(2)^(1-alpha);
            b = (1-alpha)*x(1)^alpha*x(2)^(-alpha);
        else
            a = alpha;
            b = 1-alpha;
        end
        [~,direction] = coneNorm(x(3:end));
        temp = [-a -b direction']*block(:,2:end);
        if nargin == 2
            conederiv = [conederiv temp(model.linearindicies)'];
        else
            conederiv = [conederiv (temp*dzdx)'];
        end
        top = top + n;
    end
end
conederiv = conederiv';

function dg = computeSDPDeriv(model,xevaled,newdxx,spectra)
top = startofSDPCone(model.K);
newF = [];
B=model.F_struc(:,2:end)*newdxx;
global sdpLayer

for i = 1:length(model.K.s)
    n = model.K.s(i);
    block = B(top:top+n^2-1,:);
    if isInvariantSpectralAlgorithm(model.options.slayer.algorithm)
        X = model.F_struc(top:top+n^2-1,:)*[1;xevaled];
        X = full(reshape(X,n,n));
        [~,blockdg] = sdpLayerProjectorOracle(X,block,model.options.slayer.algorithm,sdpLayer.n(i),model.options.slayer.clustertol,model.options.slayer.p);
        newF = [newF;-blockdg];
        top = top + n^2;
        continue
    end
    eigenvectors = spectra{i,1};
    if model.options.slayer.stabilize
        old = sdpLayer.eigenVectors{i};
        if isequal(size(old),[n n])
            eigenvectors = alignRepeatedEigenvectors(eigenvectors,spectra{i,2},old);
        end
        sdpLayer.eigenVectors{i} = eigenvectors;
    end
    % d'*reshape(B(:,j),n,n)*d for every variable j at once.
    newSDPblock = zeros(sdpLayer.n(i),size(block,2));
    for m = 1:sdpLayer.n(i)
        d = eigenvectors(:,m);
        P = d*d';
        newSDPblock(m,:) = P(:)'*block;
    end
    if strcmpi(model.options.slayer.algorithm,'convex') || isequal(model.options.slayer.algorithm,1)
        newSDPblock = cumsum(newSDPblock,1);
    end
    newF = [newF;newSDPblock];
    top = top + n^2;
end
dg = -newF;

function newdxx = computeMonomialVariableJacobian(model,x)
% Evaluate only nonzero powers. Each group is one partial derivative.
pattern = model.fastdiff;
x = x(:);
products = x(pattern.factor).^pattern.exponent;
if ~isempty(pattern.entry)
    products = accumarray(pattern.entry,products,[numel(pattern.c) 1],@prod,1);
end
newdxx = pattern.newdxx;
newdxx(pattern.linear_in_newdxx) = pattern.c.*products;

function V = alignRepeatedEigenvectors(V,lambda,old)
% A simple eigenvalue has a unique projector. Only a repeated root
% permits a change of basis. Rotate within the *current* eigenspace
% towards the previous basis without introducing any old directions.
same = diff(lambda)==0;
if ~any(same)
    return
end
first = find(same & [true;~same(1:end-1)]);
last = find(same & [~same(2:end);true])+1;
for i = 1:numel(first)
    j = first(i):last(i);
    [U,~,W] = svd(V(:,j)'*old(:,j));
    V(:,j) = V(:,j)*(U*W');
end

function yes = isInvariantSpectralAlgorithm(algorithm)
yes = ischar(algorithm) && any(strcmpi(algorithm,{'projector','projector-multi','signed-distance','signed-distance-multi'}));
