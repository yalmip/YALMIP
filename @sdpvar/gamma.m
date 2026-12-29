function varargout = gamma(varargin)

switch class(varargin{1})

    case 'sdpvar'
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char'

        operator = CreateBasicOperator('callback');
        operator.derivative = @(x)digamma(x).*gamma(x);
        operator.singularity = @interiorPole;
        operator.convexity = @curvature;
        operator.bounds = @bounds;
        operator.stationary = 1.4616321449683623;
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function y = digamma(x)
% MATLAB's psi requires nonnegative inputs. Reflect negative arguments
% and use sinpi to avoid argument reduction errors near integer poles.
if isa(x,'sdpvar')
    y = blackbox(x,@digamma,'derivative',@trigamma);
    return
end
y = psi(abs(x));
neg = x<0;
if any(neg(:))
    t = x(neg);
    y(neg) = psi(1-t) - pi*cospi(t)./sinpi(t);
end

function y = trigamma(x)
if isa(x,'sdpvar')
    y = blackbox(x,@trigamma);
    return
end
y = psi(1,abs(x));
neg = x<0;
if any(neg(:))
    t = x(neg);
    y(neg) = (pi./sinpi(t)).^2 - psi(1,1-t);
end

function pole = interiorPole(xL,xU)
% Split at one pole at a time, without enumerating an unbounded interval.
pole = [];
if xL<0 && xU>floor(xL)+1
    if xU>0
        k = 0;
    elseif isinf(xL)
        k = ceil(xU)-1;
    else
        k = round(xL/2+xU/2);
    end
    direction = 1-2*mod(k,2);
    pole = [k -direction*inf direction*inf];
end

function shape = curvature(xL,xU)
% |Gamma| is log-convex between consecutive poles. Do not form a
% chord through a pole, even when it occurs at a box endpoint.
if xL>0
    shape = 'convex';
elseif ceil(xL)<=xU
    shape = 'none';
elseif mod(floor(xL),2)==0
    shape = 'convex';
else
    shape = 'concave';
end

function [L,U] = bounds(xL,xU)
if xL==xU
    if xL<=0 && xL==fix(xL)
        L = inf;
        U = -inf;
    else
        L = gamma(xL);
        U = L;
    end
elseif xL>=0
    xmin = 1.4616321449683623;
    L = gamma(max(xL,min(xU,xmin)));
    if xL==0
        U = inf;
    else
        U = max(gamma(xL),gamma(xU));
    end
elseif xU>floor(xL)+1
    L = -inf;
    U = inf;
else
    % On a single negative branch |Gamma| is convex, with a unique
    % minimum. At a pole take the limit from inside the interval.
    left = inf;
    right = inf;
    if xL~=fix(xL)
        left = abs(gamma(xL));
    end
    if xU~=fix(xU)
        right = abs(gamma(xU));
    end
    U = max(left,right);
    if isfinite(left) && digamma(xL)>=0
        L = left;
    elseif isfinite(right) && digamma(xU)<=0
        L = right;
    else
        % Bound the interior minimum by a supporting tangent.
        m = xL/2+xU/2;
        L = 0;
        if m>xL && m<xU
            v = abs(gamma(m));
            slope = v*digamma(m);
            L = max(0,v+min(slope*(xL-m),slope*(xU-m))-16*eps(v));
        end
    end
    if mod(floor(xL),2)
        [L,U] = deal(-U,-L);
    end
end
