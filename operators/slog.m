function varargout = slog(varargin)
%SLOG
%
% y = SLOG(x)
%
% Computes/declares concave shifted logarithm log(1+x)
%
% Use log1p to preserve small arguments without shifting the graph or
% moving the pole at -1.

switch class(varargin{1})
    case 'double'
        varargout{1} = log1p(varargin{1});
        
    case 'sdpvar'         
        varargout{1} = check_for_special_cases(varargin{:});
        if isempty(varargout{1})
            varargout{1} = InstantiateElementWise(mfilename,varargin{:});
        end

    case 'char'
             
        operator = CreateBasicOperator('concave','increasing','callback');                
        operator.derivative = @(x) 1./(1+x);
        operator.inverse = @expm1;
        operator.domain = [-1 inf];
        
        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error([upper(mfilename) ' called with weird argument']);
end


function f = check_for_special_cases(g);
f = [];
% Check for slog(1+a(x)/y)
vars = getvariables(g);
[mt,variabletype] = yalmip('monomtable');
% All signomials
if all(variabletype(vars)==4)
    % All xi/yi
    local_mt = mt(vars,:);
    for i = 1:size(local_mt,1)
        if nnz(local_mt(i,:) < 0) ~= 1
            return
        end
        if nnz(local_mt(i,:)) >2
            return
        end
        if ~all(ismember(local_mt(i,:),[-1 0 1]))
            return
        end           
    end
    % Each entry can have a different denominator or be a constant.
    terms = cell(numel(g),1);
    for i = 1:numel(g)
        gi = extsubsref(g,i);
        if isnumeric(gi)
            terms{i} = log1p(gi);
            continue
        end
        [~,common] = find(mt(getvariables(gi),:) < 0);
        if isempty(common) || any(common~=common(1))
            terms{i} = yalmip('define',mfilename,gi);
        else
            y = recover(common(1));
            terms{i} = slogfrac([gi*y;y]);
        end
    end
    if numel(g)==1
        f = terms{1};
    else
        f = reshape(vertcat(terms{:}),size(g));
    end
end
