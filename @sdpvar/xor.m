function varargout = xor(varargin)
%XOR (overloaded)
%   
%    z = xor(x,y)
%
% It is assumed that x and y are binary variables (either explicitely
% declared using BINVAR, or constrained using BINARY.)
%
% See also SDPVAR/OR, SDPVAR/AND, SDPVAR/NOT, BINVAR, BINARY

switch class(varargin{1})
    case 'char'
        
        z = varargin{2};        
        xy = [];        
        for i = 3:nargin            
            xy = [xy varargin{i}];
        end
        % Exactly one input is true. For two inputs these are the
        % four facets of the XOR hull, even when z is free or false.
        n = numel(xy);
        count = sum(xy);
        varargout{1} = [z >= 2*xy-count, z <= count, count <= n-(n-1)*z, binary(z)];
        
        varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
        varargout{3} = xy;

    case {'sdpvar','double','logical'}
        
        varargout{1} = vectorizedlogic(@xor,varargin{:});
      
    otherwise
end


