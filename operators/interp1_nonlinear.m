function varargout = interp1_nonlinear(varargin)
%INTERP1_NONLINEAR (overloaded)

switch class(varargin{1})
    
    case 'double'
        if isempty(varargin{2})
            xifi = varargin{1};
            n = numel(xifi)/2;
            varargin{1} = xifi(1:n);
            varargin{2} = xifi(n+1:end);
        end
        varargout{1} = interp1(varargin{:});
        
    case 'char' 
        if isempty(varargin{4})
            xifi = varargin{3};
            xi = xifi(1:numel(xifi)/2);
            F = diff(xi) >= 0;
            arg = xifi;
        else
            F = [];
            arg = varargin{4};
        end
        operator = struct('convexity','none','monotonicity','none','definiteness','none','model','callback');                
        varargout{1} = F;
        varargout{2} = operator;
        varargout{3} = arg;
        
    otherwise
        error('SDPVAR/INTERP1_NONLINEAR called with strange argument');
end
