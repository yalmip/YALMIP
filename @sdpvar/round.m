function varargout=round(varargin)
%ROUND (overloaded)
% ROUND(X,N) rounds to N decimal places. Negative N rounds to the
% left of the decimal point. At a half step either adjacent value can
% satisfy the closed MILP bounds for a continuous argument.

switch class(varargin{1})
    
    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        
        x = varargin{1};
        n = 0;
        if nargin>1
            n = varargin{2};
            if nargin~=2 || ~isnumeric(n) || ~isscalar(n) || ~isreal(n) || ...
                    ~isfinite(n) || n~=fix(n) || ~isfinite(10^abs(double(n)))
                error('YALMIP:round:InvalidPrecision', ...
                    'ROUND supports a single integer decimal precision with finite scale.')
            end
            n = double(n);
        end
        if n>=0 && isIntegerAffineArgument(x,false)
            varargout{1} = x;
        else
            varargout{1} = InstantiateElementWise(mfilename,x,n);
        end
        
    case 'char' % YALMIP send 'graph' when it wants the epigraph or hypograph
        switch varargin{1}
            case {'milp','graph','exact'}
                t = varargin{2};
                X = varargin{3};
                n = varargin{4};
                integral = isIntegerAffineArgument(X,true);
                [M,m] = affineScalarBounds(X);
                if integral && n>=0
                    F = (t==X);
                elseif m==M
                    F = (t==round(m,n));
                else
                    if n==0
                        F = [X-0.5 <= t <= X+0.5, integer(t)];
                    elseif n>0
                        scale = 10^n;
                        q = intvar(1);
                        F = [scale*t==q, -0.5 <= scale*X-q <= 0.5];
                    else
                        step = 10^(-n);
                        q = intvar(1);
                        F = (t==step*q);
                        if integral && (m>=0 || M<=0 || (isfinite(m) && isfinite(M)))
                            % At an exact half step round away from zero.
                            if m>=0
                                positive = 1;
                            elseif M<=0
                                positive = 0;
                            else
                                positive = binvar(1);
                                F = [F,m*(1-positive)<=X<=M*positive];
                            end
                            F = [F,-step/2+1-positive <= X-t <= step/2-positive];
                        else
                            F = [F,-step/2 <= X-t <= step/2];
                        end
                    end
                    if isfinite(m)
                        F = [F,round(m,n) <= t];
                    end
                    if isfinite(M)
                        F = [F,t <= round(M,n)];
                    end
                end
                                 
                varargout{1} = F;
                varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
                varargout{3} = X;
                
            otherwise
                error('SDPVAR/ROUND called with CHAR argument?');
        end
    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
