function varargout = SIGN(varargin)
%SIGN (overloaded)
% Give expressions that can change sign finite bounds. Integer arguments
% have an exact zero branch. For continuous arguments, the closed branches
% meet at zero, where a strict sign test cannot be enforced by an MILP.

switch class(varargin{1})

    case 'sdpvar' 
        varargout{1} = InstantiateElementWise(mfilename,varargin{:});

    case 'char' 
        switch varargin{1}
            case {'graph','exact','integer'}

                t = varargin{2};
                X = varargin{3};
                
                [M,m] = affineScalarBounds(X);
                if m>0
                    F = (t==1);
                elseif M<0
                    F = (t==-1);
                elseif m==0 && M==0
                    F = (t==0);
                else
                    if ~isfinite(m) || ~isfinite(M)
                        warning('YALMIP:sign:UnboundedArgument', ...
                            'Supply explicit bounds on the SIGN argument to avoid artificial limits.')
                        % Estimates can limit the size of a branch, but
                        % cannot establish its sign for a shifted argument.
                        [upper,lower] = derivebounds(X);
                        limit = max(abs([upper lower]));
                        if ~isfinite(m)
                            m = -limit;
                        end
                        if ~isfinite(M)
                            M = limit;
                        end
                    end
                    % Select [m,-gap], {0} or [gap,M]. Both selectors
                    % are zero precisely on the zero branch.
                    gap = double(isIntegerAffineArgument(X,true));
                    negative = 0;
                    positive = 0;
                    if m<0
                        negative = binvar(1);
                    end
                    if M>0
                        positive = binvar(1);
                    end
                    F = [negative+positive<=1, t==positive-negative, ...
                        m*negative+gap*positive <= X <= M*positive-gap*negative];
                end

                varargout{1} = F;
                varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
                varargout{3} = X;

            otherwise
                error('SDPVAR/SIGN called with CHAR argument?');
        end
    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
