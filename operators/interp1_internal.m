function varargout = interp1_internal(varargin)
%INTERP1_INTERNAL (overloaded)

switch class(varargin{1})
    
    case 'double'
        x = varargin{1};
        xi = varargin{2};
        yi = varargin{3};
        method = varargin{4};
        if any(strcmpi(method,{'graph','lp','envelope'}))
            dyi = [];
            if nargin>=5
                dyi = varargin{5};
            end
            if strcmpi(method,'envelope')
                [xi,yi,dyi] = convhullprune(xi,yi,dyi);
            elseif ~isempty(dyi)
                [xi,order] = sort(xi);
                yi = yi(order);
                if numel(dyi)>1
                    dyi = dyi(order);
                end
            end
            if ~isempty(dyi)
                direction = tangentDirection(xi,yi);
                if direction
                    planes = yi(:)+dyi(:).*(x-xi(:));
                    val = direction*max(direction*planes);
                    val(x<min(xi) | x>max(xi)) = nan;
                    varargout{1} = val;
                    return
                end
            end
            method = 'linear';
        elseif any(strcmpi(method,{'milp','sos2'}))
            method = 'linear';
        elseif nargin>=5 && ~isempty(varargin{5})
            varargout{1} = interp1(xi,yi,x,method,varargin{5});
            return
        end
        varargout{1} = interp1(xi,yi,x,method);
        
    case 'char'
        
        t = varargin{2};
        x = varargin{3};
        xi = varargin{4};
        yi = varargin{5};
        method = varargin{6};
        dyi = varargin{7};
        
        % Adaptive gridding. i is really just the number of wanted
        % gridpoints and yi is a function handle.
        if isa(yi,'function_handle')
            [M,m] = derivebounds(x);
            xi = linspace(m,M,xi);
            yi = yi(xi);
        end
        
        if strcmpi(method,'envelope')
            [xi,yi,dyi] = convhullprune(xi,yi,dyi);
            method = 'lp';
        end
        if strcmpi(varargin{1},'graph')
            % Convexity propagation wants epi-graph models, so is that what
            % we have used for modelling?
            if strcmpi(method,'graph') || strcmpi(method,'lp')
                if isconvexdata(xi,yi)
                    % Convex case, create epi-graph
                    [Model,mono,def] = graphModel(xi,yi,x,t,dyi,1);
                    operator = struct('convexity','convex','monotonicity',mono,'definiteness',def,'model','graph');
                elseif isconvexdata(xi,-yi)
                    [Model,mono,def] = graphModel(xi,yi,x,t,dyi,-1);
                    operator = struct('convexity','concave','monotonicity',mono,'definiteness',def,'model','graph');
                else
                    Model = [];
                    operator = [];
                end
            else
                Model = [];
                operator = [];
            end
        else
            if strcmpi(method,'lp') && ~isempty(dyi)
                direction = tangentDirection(xi,yi);
                if direction
                    % The largest gap between a plane and the upper
                    % envelope is attained at one of the two endpoints.
                    L = min(xi);
                    U = max(xi);
                    planes = direction*(yi(:)+dyi(:).*(x-xi(:)));
                    left = direction*(yi(:)+dyi(:).*(L-xi(:)));
                    right = direction*(yi(:)+dyi(:).*(U-xi(:)));
                    gap = max(max(left)-left,max(right)-right);
                    d = binvar(numel(xi),1);
                    Model = [L<=x<=U, sum(d)==1, 0<=direction*t-planes<=gap.*(1-d)];
                    operator = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
                    varargout = {Model,operator,x};
                    return
                end
            end
            if strcmpi(method,'sos2') || strcmpi(method,'milp') || strcmpi(method,'lp')
                lambda = sdpvar(length(xi),1);
                Model = [sos2(lambda), x == lambda'*xi(:), t == lambda'*yi(:),lambda>=0, sum(lambda)==1];
                [mono,def] = classifyData(xi,yi);
                operator = struct('convexity','none','monotonicity',mono,'definiteness',def,'model','integer');
            elseif strcmpi(method,'graph')
                Model = [];
                operator = [];
            else
                operator = struct('convexity','none','monotonicity','none','definiteness','none','model','callback');
                % Explicit extrapolation extends the domain beyond the
                % knots, where the interpolation bounds no longer apply.
                if isempty(dyi) || isequaln(dyi,NaN)
                    Model = [min(xi) <= x <= max(xi)];
                    operator.bounds = interpolationBounds(xi,yi,method);
                else
                    Model = [];
                end
            end
        end
        
        varargout{1} = Model;
        varargout{2} = operator;
        varargout{3} = varargin{3};
        
    otherwise
        error('SDPVAR/INTERP1_INTERNAL called with strange argument');
end

function bound = interpolationBounds(x,y,method)
% A piecewise polynomial attains its extrema at an endpoint, knot or
% stationary point. Compute interior candidates once for all BNB nodes.
switch lower(method)
    case {'nearest','next','previous'}
        bound = @(L,U,varargin)deal(min(y),max(y));
        return
    case {'linear','spline','pchip','makima','cubic'}
        pp = interp1(x,y,method,'pp');
    otherwise
        bound = [];
        return
end
points = pp.breaks;
if pp.order > 2
    for i = 1:pp.pieces
        r = roots(polyder(pp.coefs(i,:)));
        r = real(r(imag(r)==0));
        width = pp.breaks(i+1)-pp.breaks(i);
        points = [points pp.breaks(i)+r(r>0 & r<width)'];
    end
end
values = ppval(pp,points);
bound = @(L,U,varargin)pieceBounds(pp,points,values,L,U);

function [lo,hi] = pieceBounds(pp,points,values,L,U)
L = max(L,pp.breaks(1));
U = min(U,pp.breaks(end));
if L>U
    lo = inf;
    hi = -inf;
    return
end
v = [ppval(pp,[L U]) values(points>L & points<U)];
lo = min(v);
hi = max(v);

function isconvex = isconvexdata(xi,yi)
spacing = diff(xi(:));
slopes = diff(yi(:))./spacing;
if all(diff(slopes)./spacing(1:end-1) >= 0)
    isconvex = 1;
else
    isconvex = 0;
end

function [Model,mono,def] = graphModel(xi,yi,x,t,dyi,direction)
xi = xi(:);
yi = yi(:);
L = min(xi);
U = max(xi);
if isempty(dyi)
    grads = diff(yi)./diff(xi);
    planes = yi(1:end-1) + grads.*(x - xi(1:end-1));
    [mono,def] = classifyData(xi,yi);
else
    % Tangent slopes may change sign even if the sampled values are
    % monotone. Bound the lines at both ends before inferring a sign.
    grads = dyi(:);
    planes = yi + grads.*(x-xi);
    endpoints = [yi+grads.*(L-xi);yi+grads.*(U-xi)];
    [mono,def] = classifyData(xi,endpoints,grads);
end
Model = [L<=x<=U, direction*(t-planes)>=0];

function direction = tangentDirection(xi,yi)
% A graph built from tangents differs from linear interpolation between
% the samples. Use the same planes for evaluation and exact LP fallback.
if isconvexdata(xi,yi)
    direction = 1;
elseif isconvexdata(xi,-yi)
    direction = -1;
else
    direction = 0;
end

function [xout,yout,dyout] = convhullprune(x,y,dy)
% Keep the lower chain in increasing knot order. Each knot is pushed
% and removed at most once, including for collinear data.
[x,order] = sort(x(:));
y = y(order);
keep = zeros(numel(x),1);
n = 0;
for i = 1:numel(x)
    while n>=2
        a = keep(n-1);
        b = keep(n);
        if (y(b)-y(a))/(x(b)-x(a)) <= (y(i)-y(b))/(x(i)-x(b))
            break
        end
        n = n-1;
    end
    n = n+1;
    keep(n) = i;
end
keep = keep(1:n);
xout = x(keep);
yout = reshape(y(keep),[],1);
dyout = dy;
if numel(dy)>1
    dyout = dy(order(keep));
end


function [mono,def] = classifyData(xi,yi,slopes)
if nargin<3
    slopes = diff(yi(:))./diff(xi(:));
end
if all(slopes >= 0)
    mono = 'increasing';
elseif all(slopes <= 0)
    mono = 'decreasing';
else
    mono = 'none';
end
if all(yi>=0)
    def = 'positive';
elseif all(yi <= 0)
    def = 'negative';
else
    def = 0;
end
