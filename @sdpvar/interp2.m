function varargout = interp2(varargin)

if nargin < 5 || ~(isa(varargin{4},'sdpvar') || isa(varargin{5},'sdpvar'))
    error('INTERP2 requires a symbolic query coordinate.');
end
if nargin == 5
    varargin{6} = 'linear';
end
if isvector(varargin{1}) && isvector(varargin{2}) && ...
        any(strcmpi(varargin{6},{'graph','lp','sos2','milp'}))
    [varargin{1},varargin{2}] = meshgrid(varargin{1},varargin{2});
end
if any(any(isnan(varargin{1}))) || any(any(isnan(varargin{2})))
    error('Interpolation grid contains NaNs');
end
if any(any(isnan(varargin{3})))
    error('Interpolation data contains NaNs');
end
if strcmpi(varargin{6},'graph') && ~isconvexmeshdata(varargin{1},varargin{2},varargin{3})
    error('Triangulation of data has to be convex or concave for graph approximant');
end

% Equal shapes give paired queries. Oppositely oriented vectors describe
% a grid with one column per x and one row per y, as in numeric INTERP2.
x = varargin{4};
y = varargin{5};
if ~isequal(size(x),size(y))
    if (size(x,1)==1 && size(y,2)==1) || (size(x,2)==1 && size(y,1)==1)
        x = repmat(reshape(x,1,[]),numel(y),1);
        y = repmat(reshape(y,[],1),1,size(x,2));
    else
        error('YALMIP:interp2:QuerySize','Supply matching query arrays or grid vectors.');
    end
end
data = varargin([1:3 6:end]);
if numel(x)==1
    varargout{1} = yalmip('define','interp2_internal',[x;y],data{:});
    return
end
points = [reshape(x,1,[]);reshape(y,1,[])];
values = cell(numel(x),1);
for k = 1:numel(x)
    q = extsubsref(points,1:2,k);
    if isa(q,'sdpvar')
        values{k} = yalmip('define','interp2_internal',q,data{:});
    else
        values{k} = interp2_internal(q,data{:});
    end
end
varargout{1} = reshape(vertcat(values{:}),size(x));
