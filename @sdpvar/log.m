function varargout = log(varargin)

switch class(varargin{1})

    case 'sdpvar'
        if ~isreal(varargin{1})
            varargout{1} = complex_elementwise_internal(varargin{1},mfilename);
            return
        end
         % Try to detect logsumexp construction etc
        varargout{1} = check_for_special_cases(varargin{:});
        % Nope, then just define this logarithm
        if isempty(varargout{1})
            varargout{1} = InstantiateElementWise(mfilename,varargin{:});
        end
        
    case 'char'
                    
        operator = CreateBasicOperator('concave','increasing','callback');                             
        operator.derivative = @(x)1./x;
        operator.inverse = @(x)(exp(x));
        operator.domain = [0 inf];
        operator.singularity = [0 -inf -inf] ;

        varargout{1} = [];
        varargout{2} = operator;
        varargout{3} = varargin{3};

    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

function f = check_for_special_cases(x)
f = [];
% Check for log(1+x)
base = getbase(x);
if all(base(:,1)==1)
    f = slog(x-1);
    return;
end
% The logdet and log(sum(exp(x))) shortcuts require a scalar argument.
if numel(x)~=1 || base(1)~=0
    return
end
if ~all(base(2:end)==1)
    return
end
vars = getvariables(x);
models = yalmip('extstruct',vars);
% Ordinary variables may leave empty cells or trailing missing entries.
% A shortcut must account for every term in the sum.
if isempty(models)
    return
elseif isstruct(models)
    models = {models};
elseif numel(models)~=numel(vars) || any(cellfun('isempty',models))
    return
end
% LOG(DET(X))
if length(models)==1
    if strcmp(models{1}.fcn,'det_internal')
        n = length(models{1}.arg{1});
        try
            f = logdet(reshape(models{1}.arg{1},sqrt(n),sqrt(n)));
        catch
        end
        return
    end
end
% LOG(EXP(x1)+...+EXP(xn))
for i = 1:length(models)
    if ~strcmp(models{i}.fcn,'exp')        
        return
    end      
end
p = cellfun(@(model)model.arg{1},models,'UniformOutput',false);
f = logsumexp(vertcat(p{:}));

