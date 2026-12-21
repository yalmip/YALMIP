function varargout=std(varargin)
%STD (overloaded)
%
% V = std(x)

switch class(varargin{1})

    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        X = varargin{1};
        if nargin > 1 || min(size(X))>1
            error('SDPVAR/STD only supports simple 1-D standard deviation');
        end
        if length(X)==1
            varargout{1} = 0;
        else
            varargout{1} = yalmip('define',mfilename,X);
        end
    case 'char'
        t = varargin{2};
        X = varargin{3};
        n = length(X);
        centered = reshape(X,n,1)-sum(X)/n;
        switch varargin{1}
            case 'graph'
                F = cone(centered,sqrt(n-1)*t);
                varargout{1} = F;
                varargout{2} = struct('convexity','convex','monotonicity','none','definiteness','positive','model','graph');
                varargout{3} = X;

            case 'exact'
                F = [centered'*centered == (n-1)*t^2, t>=0];
                varargout{1} = F;
                varargout{2} = struct('convexity','convex','definiteness','positive','model','exact');
                varargout{3} = X;
            otherwise
                error('Unknown model in SDPVAR/STD');
        end
    otherwise
        error('Weird first argument in SDPVAR/STD')
end
