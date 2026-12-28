function V = vertexenumerate(A,b,x0,projection)
A = full(A);
b = full(b);
if size(A,2)==1
    % A projected interval can be translated or even a singleton.
    % Compute its endpoints directly, without dividing by shifted slacks.
    pos = A>0;
    neg = A<0;
    lo = max(b(neg)./A(neg));
    hi = min(b(pos)./A(pos));
    % Never sort inverted endpoints into a nonempty interval. A small
    % absolute gap can be arbitrarily large in the original constraint.
    if any(b(A==0)<0)
        error('YALMIP:EmptyUncertaintySet','The polytope is empty.');
    elseif isempty(lo) || isempty(hi)
        error('Polytope is unbounded');
    elseif lo>hi
        if nargin>3 && ~isempty(projection)
            % Projection by SVD can move the two sides of a singleton
            % apart. Accept one point only if it satisfies the original
            % inequalities within their own dot-product roundoff.
            V = lo/2+hi/2;
            w = projection.origin+projection.direction*V;
            scale = abs(projection.b)+abs(projection.A)*abs(w);
            tol = 16*eps*(numel(w)+1)*scale;
            if all(isfinite(tol)) && all(projection.A*w-projection.b<=tol)
                return
            end
        end
        error('YALMIP:EmptyUncertaintySet','The polytope is empty.');
    end
    V = unique([lo hi]);
    return
end
% Shift origin
b = b - A*x0;
if any(b<0)
    error('Shift failure in vertexenumerate')
end
n = size(A,2);
m = size(A,1);
% Scale b
A = A ./ repmat(b,1,n);
% Lift and find rays
k = convhulln([A;zeros(1,n)]);
if any(k(:)>size(A,1))
    error('Polytope is unbounded');
end
V = [];
% Find solutions
rhs = ones(n,1);
for j = 1:size(k,1)
    V = [V A(k(j,:),:)\rhs];
end
% Map back
V = V + repmat(x0,1,size(V,2));
V = unique(V','rows')';
