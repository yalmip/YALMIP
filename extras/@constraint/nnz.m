function varargout = nnz(varargin)
%NNZ Count satisfied rows of an equality or elementwise inequality.
%
% The integer model of a continuous equality separates zero from nonzero
% by 1e-4. For continuous inequalities either indicator is possible on
% the boundary. Discrete rows use their own unit of separation.

switch class(varargin{1})
    case 'constraint'
        varargout{1} = yalmip('define','nnz',varargin{1});
    case 'char'
        t = varargin{2};
        % Constant true rows contribute to the count, so keep them.
        C = lmi(varargin{3},[],[],1);
        x = reshape(sdpvar(C),[],1);
        graph = strcmp(varargin{1},'graph');
        switch settype(C)
            case 'equality'
                % Every residual is either zero or nonzero. Maximizing
                % satisfied equalities minimizes the number of nonzeros.
                F = nnz_internal(numel(x)-t,x,~graph,1e-4);
            case 'elementwise'
                F = countNonnegative(t,x,graph);
            otherwise
                error('YALMIP:nnz:UnsupportedConstraint', ...
                    'NNZ supports only elementwise inequalities and equalities.');
        end
        varargout{1} = F;
        if graph
            varargout{2} = struct('convexity','concave','monotonicity','none','definiteness','none','model','graph');
        else
            varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
        end
        varargout{3} = x;
end

function F = countNonnegative(t,x,graph)
[x,discrete] = normalizeDiscreteRows(x);
[M,m] = signBranchBounds(x,'nnz');
known = nnz(m>=0);
rows = find(m<0 & M>=0);
if isempty(rows)
    F = (t==known);
else
    d = binvar(numel(rows),1);
    F = [t==known+sum(d),x(rows)>=m(rows).*(1-d)];
    if ~graph
        % A discrete row is false only when it is at least one unit below zero.
        gap = double(discrete(rows));
        F = [F,x(rows)<=M(rows).*d-gap.*(1-d)];
    end
end
if known
    % Retain the variables of proven rows without adding selectors.
    % Otherwise an unused bit in nnz(b>=0) has no value after solving.
    proved = x(m>=0);
    if isa(proved,'sdpvar')
        F = [F,proved>=0];
    end
end
