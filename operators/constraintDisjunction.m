function varargout = constraintDisjunction(varargin)
% A list is one disjunct and is true when all of its constraints hold.

varargin = varargin(~cellfun('isempty',varargin));
switch class(varargin{1})
    case 'char'
        z = varargin{2};
        [~,m] = derivebounds(z);
        required = m > 0;
        F = [];
        x = [];
        q = [];
        for j = 3:numel(varargin)
            X = varargin{j};
            switch class(X)
                case 'sdpvar'
                    % Nested operators are expanded through the dependencies.
                    xi = X;
                case {'constraint','lmi'}
                    xi = binvar(1,1);
                    if required
                        % One true disjunct suffices when the OR is required.
                        F = [F,implies_internal(xi,X)];
                    else
                        % A negated or reused OR also needs the reverse link.
                        F = [F,iff_internal(xi,X)];
                    end
                    q = [q;reshape(sdpvar(X),[],1)];
                case {'logical','double'}
                    xi = double(logical(X));
                otherwise
                    error('YALMIP:or:UnsupportedOperand','Unsupported operand in a constraint disjunction.');
            end
            x = [x xi];
        end
        if required
            varargout{1} = [F,sum(x)>=1,z==1];
        else
            varargout{1} = [F,sum(x)>=z,z>=x,binary(z)];
        end
        varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
        varargout{3} = [x(:);q];
    case {'sdpvar','constraint','lmi','logical','double'}
        varargout{1} = yalmip('define','or',varargin{:});
end
