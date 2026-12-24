function F = linearnegativeconstraint_iff_binary(f,X,M,m,eps);
% Big-M for f<=0 iff X==1. Assumes f and X vectors of same size

if nargin < 3 | isempty(M)
    [M,m,infbound] = derivebounds(f);
    if infbound
        warning('You have unbounded variables in IFF leading to a lousy big-M relaxation.');
    end
end

if length(X) ~= length(f)
    error('Inconsistent sizes in linearnegativeconstraint_implies_binary: Report bug');
end

% X == 1 implies f<=0
F = [f <= M.*(1-X)];

% X == 0 means f > 0. For integer-affine rows this is exactly f >= 1.
% For continuous rows retain the closed relaxation f >= 0.
declared = [yalmip('tempintvariables') yalmip('tempbinvariables')];
B = getbase(f);
other = find(~ismember(getvariables(f),declared));
gap = double(~any(B~=fix(B),2) & ~any(B(:,other+1),2));
F = [F, f >= gap+(m-gap).*X];
