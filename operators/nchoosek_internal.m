function varargout = nchoosek_internal(n,k,varargin)
% Evaluate the same scalar binomial coefficients as the integer model.
% Numeric NCHOOSEK treats a vector as a set and errors when k>n.
if ischar(n)
    [varargout{1:nargout}] = nchoosek(n,k,varargin{:});
else
    values = zeros(size(n));
    for i = 1:numel(n)
        if n(i)<0 || ~isfinite(n(i)) || n(i)~=fix(n(i))
            values(i) = NaN;
        elseif n(i)>=k
            values(i) = nchoosek(n(i),k);
        end
    end
    varargout{1} = values;
end
