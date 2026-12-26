function varargout = xor(varargin)
%XOR (overloaded)
%   
%    z = xor(x,y)
%    z = xor(x,y,...) is true for an odd number of true inputs.
%    z = xor(x) reduces over all entries of x.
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
        n = numel(xy);
        count = sum(xy);
        if n == 2
            % The four facets of the two-input XOR hull.
            varargout{1} = [z >= 2*xy-count, z <= count, count <= 2-z, binary(z)];
        else
            % Match repeated binary XOR without enumerating all subsets.
            pairs = intvar(1);
            varargout{1} = [count == 2*pairs+z, 0 <= pairs <= floor(n/2), binary(z)];
        end
        
        varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
        varargout{3} = xy;

    case {'sdpvar','double','logical'}
        
        varargout{1} = vectorizedlogic(@xor,varargin{:});
      
    otherwise
end


