function varargout = blackbox(varargin)
%BLACKBOX Define user-specified function
%
% y = blackbox(x,f,properties)
%
% f     : Function handle 
% x     : SDPVAR
%
% Operator properties can be supplied to help the global 
% solver BMIBNB when branching and performing bound propagation.
% For continuous inputs supply 'bounds', @(L,U)[lower upper] or suitable
% shape properties. Sampling alone cannot certify global bounds.
% For vector outputs the bound callback can return one row per output.
% For a scalar input, 'stationary' accepts a location, a [location value]
% pair, or a function of (lower,upper) returning either form. To return
% multiple points use a function with two outputs [locations,values].
%
% 'convex','concave','positive','negative','increasing','decreasing'
%
% Operator functions can also be supplied with the most important one
% being 'derivative' which is used also in local solvers.
%
% Example
%
% y = blackbox(x,@(x)sin(x).^2,'positive','derivative',@(x)2.*sin(x).*cos(x))
%
% See also SDPVAR

if ~isa(varargin{1},'char') && any(strcmp(cellfun(@class,varargin,'UniformOutput',0),'sdpvar'))
        
    dataExample =  zeros(size(varargin{1},1),size(varargin{1},2));%varargin_copy{1};
    try
        output = feval(varargin{2},dataExample);
    catch
        dataExample = value(varargin{1});    
        try
            output = feval(varargin{2},dataExample);
        catch
            warning('Cannot figure out output dimension. Assuming 1x1. Assign a reasonable value to the decision variable to avoid this warning');
            output = 0;
        end
    end
    
    operator = CreateBasicOperator('callback');
    reading = 3;
    while reading <= nargin
        name = varargin{reading};
        if isa(name,'string') && isscalar(name)
            name = char(name);
        end
        if ~ischar(name)
            error('YALMIP:blackbox:InvalidProperty','Expected a property name.');
        end
        reading = reading + 1;
        switch name
            case {'convex','concave'}
                operator.convexity = name;
            case {'positive','negative'}
                operator.definiteness = name;
            case {'increasing','decreasing'}
                operator.monotonicity = name;
            case {'derivative','bounds','convexhull','stationary'}
                if reading > nargin
                    error('YALMIP:blackbox:MissingValue','Missing value for %s.',name);
                end
                operator.(name) = varargin{reading};
                reading = reading + 1;
            otherwise
                error('YALMIP:blackbox:InvalidProperty','Unknown property %s.',name);
        end
    end
    % Populate completely to save for later 
    operator = assertOperatorProperties(operator);
    if numel(output) == 1
        if numel(dataExample)>1
            f = varargin{2};
            inputSize = size(dataExample);
            varargin{2} = @(x)f(reshape(x,inputSize));
            if ~isempty(operator.derivative)
                df = operator.derivative;
                operator.derivative = @(x)reshape(df(reshape(x,inputSize)),[],1);
            end
            if ~isempty(operator.bounds)
                bound = operator.bounds;
                operator.bounds = @(L,U)bound(reshape(L,inputSize),reshape(U,inputSize));
            end
        end        
        varargin = {varargin{1:2},operator};
        varargout{1} = yalmip('define',mfilename,varargin{:});
    else
        % Each output can depend on the entire input, e.g. flipud(x).
        x = varargin{1};
        f = varargin{2};
        inputSize = size(x);
        y = cell(numel(output),1);
        for i = 1:numel(output)
            component = @(z)selectOutput(f(reshape(z,inputSize)),i);
            props = operator;
            if ~isempty(operator.bounds)
                bound = operator.bounds;
                props.bounds = @(L,U)selectBounds(bound(reshape(L,inputSize),reshape(U,inputSize)),i);
            end
            if ~isempty(operator.derivative)
                df = operator.derivative;
                props.derivative = @(z)selectDerivative(df(reshape(z,inputSize)),i,numel(z));
            end
            y{i} = yalmip('define',mfilename,x(:),component,props);
        end
        varargout{1} = reshape(vertcat(y{:}),size(output));
    end
    return  
end

switch class(varargin{1})
    
    case {'struct','double'} % What is the numerical value of this argument (needed for displays etc)
        varargout{1} = feval(varargin{2},varargin{1});
        
    case 'char' % YALMIP sends 'model' when it wants the epigraph or hypograph
        
        % Bounds and cuts must follow from supplied information. Samples
        % alone cannot certify a bound or enclosure of a continuous graph.
        operator = varargin{end};
        if isempty(operator.convexhull) && isempty(operator.derivative) && ...
                ~isempty(operator.bounds) && isscalar(varargin{3}) && ...
                (isequal(operator.convexity,'convex') || isequal(operator.convexity,'concave'))
            f = varargin{4};
            bounds = operator.bounds;
            direction = 2*isequal(operator.convexity,'convex')-1;
            operator.convexhull = @(L,U)secantCuts(L,U,f,bounds,direction);
        end
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end

function y = selectOutput(values,i)
y = values(i);

function limits = selectBounds(values,i)
if numel(values)==2
    limits = values;
elseif size(values,2)==2
    limits = values(i,:);
else
    error('YALMIP:blackbox:InvalidBounds','Expected [lower upper] rows for the outputs.');
end

function g = selectDerivative(J,i,n)
if isvector(J) && numel(J)==n
    % Elementwise derivative supplied as the diagonal of the Jacobian.
    if isa(J,'sdpvar')
        % Assigning into a double array would evaluate J at the current point.
        g = [zeros(i-1,1);J(i);zeros(n-i,1)];
    else
        g = zeros(n,1);
        g(i) = J(i);
    end
else
    g = J(i,:).';
end

function [Ax,Ay,b,K] = secantCuts(L,U,f,bounds,direction)
% Work with a convex function by negating concave functions. The full
% chord is an upper bound. Each short chord is a lower bound outside
% its own interval. Shift it down to cover the interval itself as well.
Ax = [];
Ay = [];
b = [];
K = [];
if ~isfinite(L) || ~isfinite(U) || U<=L || ~isfinite(U-L)
    return
end
left = direction*f(L);
right = direction*f(U);
if ~isreal([left right]) || ~all(isfinite([left right]))
    return
end
Ax = (left-right)/(U-L);
Ay = direction;
scale = max(abs([left right]));
b = max(left+Ax*L,right+Ax*U) + 16*eps(max([scale abs(Ax*L) abs(Ax*U)]));

% Enlarge the short chord if a large offset would swamp the change in f.
% For the left chord we extrapolate right, so round its slope down.
% For the right chord we extrapolate left and round the slope up.
variation = abs(right-left);
if variation == 0
    % A symmetric function can still vary substantially inside the box.
    limits = bounds(L,U);
    if numel(limits)==2 && all(isfinite(limits))
        variation = abs(limits(2)-limits(1));
    end
end
step = sqrt(16*eps(scale)/max(variation,realmin));
delta = min(0.25,max(sqrt(eps),step))*(U-L);
for interval = [L L+delta;U-delta U]'
    a = interval(1);
    c = interval(2);
    if c<=a, continue; end
    fa = direction*f(a);
    fc = direction*f(c);
    limits = bounds(a,c);
    if numel(limits)~=2 || ~isreal([fa fc limits(:)']) || ...
            ~all(isfinite([fa fc limits(:)']))
        continue
    end
    errorBound = 16*eps(max(abs([fa fc])));
    slope = (fc-fa+(1-2*(a==L))*errorBound)/(c-a);
    % Place the whole short chord below the supplied lower bound.
    offset = max(slope*a,slope*c)-min(direction*limits);
    margin = 16*eps(max(abs([slope*a slope*c limits(:)'])));
    Ax(end+1,1) = slope;
    Ay(end+1,1) = -direction;
    b(end+1,1) = offset+margin;
end
K.f = 0;
K.l = numel(b);
