function [Model,Properties] = sumk_generator(X,k,t,w,absolute)
% Weighted sums of largest entries or eigenvalues, optionally in magnitude.
if nargin < 5
    absolute = false;
end
n = size(X,1);
vector = min(size(X))==1;
Properties = struct('convexity','convex','monotonicity','none','definiteness','none','model','graph');
if absolute
    Properties.definiteness = 'positive';
elseif vector
    Properties.monotonicity = 'increasing';
end

% Sum the first j entries with coefficient w(j)-w(j+1), taking w(k+1)=0.
% A repeated weight needs only one epigraph at the end of its run.
if isscalar(w)
    ranks = k;
    weights = w;
else
    w = w(:);
    delta = -diff([w(1:k);0]);
    ranks = find(delta);
    weights = delta(ranks);
end
if k==0 || ~any(weights)
    Model = (t>=0);
    return
end

r = numel(ranks);
s = sdpvar(r,1);
cost = (weights.*ranks).'*s;
if vector
    % Each active rank has one nonnegative slack per input entry.
    Z = sdpvar(numel(X),r,'full');
    U = Z + repmat(s.',numel(X),1);
    if absolute && ~isreal(X)
        % Share each complex magnitude across all active ranks.
        a = sdpvar(numel(X),1);
        Model = [Z(:)>=0,cone([a.';real(X(:)).';imag(X(:)).']),U(:)>=repmat(a,r,1)];
    else
        V = repmat(X(:),1,r);
        Model = [Z(:)>=0,U(:)>=V(:)];
        if absolute
            Model = [Model,U(:)>=-V(:)];
        end
    end
    cost = cost + sum(Z,1)*weights;
else
    Model = [];
    for i = 1:r
        Z = sdpvar(n,n);
        U = Z + s(i)*speye(n);
        Model = [Model,Z>=0,U>=X];
        if absolute
            Model = [Model,U>=-X];
        end
        cost = cost + weights(i)*trace(Z);
    end
end
Model = [Model,t>=cost];
