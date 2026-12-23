function varargout = sumk_internal(name,varargin)
% Shared argument handling for SUMK and SUMABSK.
absolute = strcmp(name,'sumabsk');
if nargin<3
    error('%s needs at least two arguments.',name);
end
if ischar(varargin{1})
    if ~strcmp(varargin{1},'graph')
        varargout = {[],[],[]};
        return
    end
    t = varargin{2};
    X = varargin{3};
    k = min(varargin{4},length(X));
    w = 1;
    if numel(varargin)==5
        w = varargin{5};
    end
    if absolute
        [varargout{1},varargout{2}] = sumabsk_generator(X,k,t,w);
    else
        [varargout{1},varargout{2}] = sumk_generator(X,k,t,w);
    end
    varargout{3} = X;
    return
end

X = varargin{1};
k = varargin{2};
if ~isnumeric(k) || ~isscalar(k) || ~isreal(k) || k<0 || k~=fix(k)
    error('YALMIP:InvalidSumK','k must be a nonnegative integer.');
end
k = min(length(X),double(k));
varargin{2} = k;
vector = min(size(X))==1;
if ~vector && ~issymmetric(X)
    error('%s can only be applied to vectors and symmetric matrices.',name);
end
w = 1;
if numel(varargin)==3
    w = varargin{3};
    % Form the weight differences in floating point. Unsigned subtraction
    % would otherwise saturate at zero even for distinct weights.
    if isnumeric(w)
        w = double(w);
    end
    if ~isnumeric(w) || ~isreal(w) || ~isvector(w) || ...
            (~isscalar(w) && numel(w)<k) || any(~isfinite(w)) || any(w<0) || any(diff(w)>0)
        error('YALMIP:InvalidSumKWeights','Supply a nonnegative scalar or at least k nonnegative, nonincreasing weights.');
    end
    varargin{3} = w;
end
if isa(X,'sdpvar')
    varargout{1} = yalmip('define',name,varargin{:});
else
    if ~vector
        X = eig(X);
    end
    if absolute
        X = abs(X);
    end
    sorted = sort(X(:),'descend');
    if ~isscalar(w)
        w = w(:);
        w = w(1:k);
    end
    varargout{1} = sum(sorted(1:k).*w);
end
