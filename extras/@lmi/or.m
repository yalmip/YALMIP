function varargout = or(varargin)
%OR (overloaded)

if nargin == 1
    varargout{1} = varargin{1};
elseif ischar(varargin{1})
    [varargout{1:nargout}] = constraintDisjunction(varargin{:});
else
    % Keep list OR a constraint, backed by a reusable binary indicator.
    varargout{1} = (constraintDisjunction(varargin{:}) == 1);
end
