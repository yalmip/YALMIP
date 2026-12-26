function varargout=fix(varargin)
%FIX (overloaded)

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
                y = [y;fix(xi)];
            else
                y = [y;yalmip('define',mfilename,xi)];
            end
        end
        y = reshape(y,dim);
        varargout{1} = y;
        
    case 'char' % YALMIP send 'graph' when it wants the epigraph or hypograph
        switch varargin{1}
            case {'milp','graph','exact'}
                % Description using epigraphs
                t = varargin{2};
                X = varargin{3};
                
                [a,d,discrete] = discreteScalarRatio(X,1);
                if discrete && d==1
                    F = (t == X);
                else
                    % For continuous arguments use the closure at a jump.
                    % Offsetting both endpoints excludes every integer.
                    F = [integer(t),truncatedQuotientBounds(a,t,d,d-discrete)];
                end
                
                varargout{1} = F;
                varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
                varargout{3} = X;
                
            otherwise
                error('SDPVAR/FIX called with CHAR argument?');
        end
    otherwise
        error('Strange type on first argument in SDPVAR/FIX');
end
