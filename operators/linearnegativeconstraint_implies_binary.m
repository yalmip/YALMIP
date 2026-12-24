function F = linearnegativeconstraint_implies_binary(f,X,M,m,eps,discrete)
% Big-M for f<=0 implies X==1. Assumes f and X vectors of same size

if nargin < 3 | isempty(M)
    [M,m,infbound] = derivebounds(f);
    if infbound
        warning('You have unbounded variables in IFF leading to a lousy big-M relaxation.');
    end
end

if nargin < 5
    eps = 1e-5;
end

if length(X) ~= length(f)
    error('Inconsistent sizes in linearnegativeconstraint_implies_binary: Report bug');
end

% X==0 requires f>0. This is exactly f>=1 on integer-affine rows.
if nargin < 6
    discrete = repmat(isIntegerAffineArgument(f,true),numel(f),1);
end
margin = -eps*ones(numel(f),1);
margin(discrete) = 1;
F = [f >= margin + (m-margin).*X];
