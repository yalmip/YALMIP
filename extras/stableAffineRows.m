function [v,scale] = stableAffineRows(b,A,x)
% Evaluate b+A*x, recovering small residuals lost to cancellation.
v = b+A*x;
scale = abs(b)+abs(A)*abs(x);
rows = find(abs(v)<sqrt(eps)*scale & isfinite(scale));
if isempty(rows)
    return
end
% Select the affected sparse rows once. Each dot product then visits
% only its own nonzero coefficients, even for many parameter columns.
columns = A(rows,:)';
% A single signed unit coefficient leaves just one rounded addition.
% Skip those common bound shifts even if an entire batch cancels to zero.
simple = sum(spones(columns),1)==1 & sum(abs(columns),1)==1;
for k = find(~simple)
    i = rows(k);
    [j,~,c] = find(columns(:,k));
    z = x(j);
    v(i) = linearObjectiveValue(b(i),c(:),z(:));
    if nargout>1 && v(i)~=0
        % A constant row still needs a relative tolerance for decimal
        % data such as .1+.2=.3. Large cancelling terms must not hide
        % a violation comparable to an entire smaller contribution.
        terms = abs([b(i);c(:).*z(:)]);
        terms = terms(terms~=0);
        scale(i) = min(scale(i),numel(terms)*min(terms));
    end
end
