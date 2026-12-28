function varargout = harmmean_internal(varargin)
% Scalar harmonic mean and its hypograph for a single column.
if isnumeric(varargin{1})
    x = varargin{1}(:);
    scale = full(min(x));
    if any(isnan(x)) || scale<0
        varargout{1} = NaN;
    elseif scale==0 || isinf(scale)
        varargout{1} = scale;
    else
        % Avoid overflowing the reciprocal of a small positive entry.
        varargout{1} = scale*(numel(x)/sum(scale./x));
    end
elseif strcmp(varargin{1},'graph')
    t = varargin{2};
    X = varargin{3}(:);
    n = length(X);
    z = sdpvar(n,1);
    F = [X >= 0, sum(z) <= n*t];
    F = [F, cone([(X+z)';(X-z)';2*repmat(t,1,n)])];
    varargout{1} = F;
    varargout{2} = struct('convexity','concave','monotonicity','increasing','definiteness','positive');
    varargout{3} = X;
else
    varargout = {[],[],[]};
end
