function varargout = crossentropy(varargin)
% CROSSENTROPY
%
% y = CROSSENTROPY(x,y)
%
% Computes/declares cross entropy -sum(x.*log(y))
%
% See also ENTROPY, KULLBACKLEIBLER

switch class(varargin{1})
       
    case {'sdpvar','ndsdpvar','double'}
        
        varargin{1} = reshape(varargin{1},[],1);
        varargin{2} = reshape(varargin{2},[],1);
        
        if length(varargin{1})~=length(varargin{2})
            if length(varargin{1})==1
                varargin{1} = repmat(varargin{1},length(varargin{2}),1);
            elseif  length(varargin{2})==1
                varargin{2} = repmat(varargin{2},length(varargin{1}),1);
            else
                error('Dimension mismatch in crossentropy')
            end
        end
        
        % A structurally zero weight contributes nothing, even when the
        % corresponding probability is zero. Remove the term before
        % differentiating so neither log(0) nor 0/0 enters the Jacobian.
        if isnumeric(varargin{1})
            keep = varargin{1}~=0;
        else
            keep = any(getbase(varargin{1}),2);
        end
        if ~any(keep)
            varargout{1} = 0;
            return
        elseif ~all(keep)
            varargin{1} = extsubsref(varargin{1},keep);
            varargin{2} = extsubsref(varargin{2},keep);
        end
        z = [varargin{1};varargin{2}];
        if isnumeric(z)
            varargout{1} = crossentropy_internal(z);
        else
            varargout{1} = yalmip('define','crossentropy_internal',z);
        end
            
    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end




