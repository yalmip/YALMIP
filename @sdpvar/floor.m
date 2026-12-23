function varargout=floor(varargin)
%FLOOR (overloaded)

switch class(varargin{1})
    
    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        
        x = varargin{1};
        if isIntegerAffineArgument(x,false)
            varargout{1} = x;
            return
        end
        dim = size(x);
        x = reshape(x,prod(dim),1);
        y = [];
        for i = 1:prod(dim)
            xi = extsubsref(x,i);
            if isnumeric(xi)
                y = [y;floor(xi)];
            else
                y = [y;yalmip('define',mfilename,xi)];
            end
        end
        y = reshape(y,dim);
        varargout{1} = y;
        
    case 'char'
        
        t = varargin{2};
        X = varargin{3};
        
        if isIntegerAffineArgument(X,true)
            F = (t == X);
        else
            F = [X-1 <= t <= X, integer(t)];
            [M,m,unbounded] = derivebounds(X);
            if ~unbounded
                F = [F, floor(m) <= t <= floor(M)];
            end
        end
        
        varargout{1} = F;
        varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
        varargout{3} = X;
    otherwise
        error('Strange type on first argument in SDPVAR/FLOOR');
end
