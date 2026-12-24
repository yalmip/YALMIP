function result = vectorizedlogic(fun,varargin)
if numel(varargin)==1
    % Reduce over all entries, including columns of a matrix.
    x = varargin{1};
    result = x(1);
    for i = 2:numel(x)
        result = fun(result,x(i));
    end
    return
end

name = func2str(fun);
dim = size(varargin{1});
for i = 2:numel(varargin)
    sz = size(varargin{i});
    if any(dim~=sz & dim~=1 & sz~=1)
        error('YALMIP:logic:DimensionMismatch','Incompatible dimensions for %s.',name);
    end
    dim(dim==1) = sz(dim==1);
end
if prod(dim)==1
    result = yalmip('define',name,varargin{:});
    return
elseif prod(dim)==0
    result = zeros(dim);
    return
end

% Expand singleton dimensions before indexing the arguments in lockstep.
for i = 1:numel(varargin)
    sz = size(varargin{i});
    if ~isequal(sz,dim)
        varargin{i} = repmat(varargin{i},dim./sz);
    end
end
entries = cell(prod(dim),1);
args = cell(size(varargin));
for j = 1:prod(dim)
    for i = 1:numel(varargin)
        args{i} = varargin{i}(j);
    end
    entries{j} = yalmip('define',name,args{:});
end
result = reshape(vertcat(entries{:}),dim);
