function varargout = lmior(varargin)
% Compatibility with models saved using the former list OR operator.
if ischar(varargin{1})
    [varargout{1:nargout}] = constraintDisjunction(varargin{:});
else
    varargout{1} = or(varargin{:});
end
