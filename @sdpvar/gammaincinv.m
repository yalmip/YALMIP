function varargout = gammaincinv(varargin)

if nargin ~= 2
    error('gammaincinv requires two arguments.');
end

if isa(varargin{1},'sdpvar') && isa(varargin{2},'sdpvar')
    error('Only one argument in gammaincinv(X,A) can be an SDPVAR');
end

switch class(varargin{1})
    case 'double'
        
        if ~isreal(varargin{1}) || ~all(varargin{1}(:)>=0 & varargin{1}(:)<1)
            error('YALMIP:SpecialFunction:Domain','X must be in [0,1) in gammaincinv(X,A)')
        end
        varargout{1} = instantiatePaired('gammaincinv_a',varargin{2:-1:1});
        
    case 'sdpvar'
        
        if ~isreal(varargin{2}) || ~all(varargin{2}(:)>=0)
            error('YALMIP:SpecialFunction:Domain','A must be real and non-negative in gammaincinv(X,A)');
        end
        varargout{1} = instantiatePaired('gammaincinv_x',varargin{:});
        
    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end
