function varargout = implies(varargin)
%IMPLIES Logical implication
%
% IMPLIES(X,Y) creates a mixed integer representation of
% the constraint X --> Y, i.e. Y is true if X is true.
%
% Syntax
%   F = implies(X,Y,tol)
%
% Input
%   X : binary SDPVAR variable or a constraint
%   Y : binary SDPVAR variable or a constraint
%  tol: Optional threshhold for defining zero (see NOTE)
%
% Output
%   F : SET object
%
% Examples
%
%  binvar X Y; F = implies(X,Y);
%  binvar X;sdpvar Y; F = [implies(X,Y>=5), -10 <= Y <= 100];
%  binvar X;Y=sdpvar(3,1); F = [implies(X,[sum(Y);Y(2)]>=[5;0]), -1<= Y <= 10];
%
% Note
%
%  All variables in the expressions have to be explicitly bounded somewhere
%  in the model (implicit constraints are not sufficients such as [Y <= Z,...,Z<= 10]
%
%  Using implies with X non-binary is highly sensitive numerically.
%  The problem comes from the definition of 0 in a floating-point
%  environment, and precision in the solver. To account for this,
%  the user can supply a third argument to define a dead-zone around
%  zero, i.e Implies(X<=0,Y) will be replaced with IMPLIES(X<=-tol,Y)
%  Note, you typically need to tweak this number for your
%  application/solver. The default tolerance is 1e-5. For inequalities,
%  positive tolerances are cautious and negative tolerances are aggressive.
%  For an equality X==0 either sign gives a band around zero of radius
%  abs(tol), with a 1 percent feasibility margin at the edges. Integer-
%  affine rows with a known discrete gap use it in place of the tolerance.
%
%   See also @SDPVAR/AND, @SDPVAR/OR, IFF

% There are some cases to take care of...
%
% X --> Y     binary/binary :                     Implemented
% X --> Y     binary/(LP,equality,sdp)            Implemented
% X --> Y     (LP,equality,sdp)/binary            Not implemented
% X --> Y     (LP,equality,sdp)/(LP,equality,sdp) Not implemented

X = varargin{1};
Y = varargin{2};

if isempty(X)
    varargout{1} = [];
    return
elseif islogical(X) || (isa(X,'double') && all(X(:)==0 | X(:)==1))
    varargout{1} = constantAntecedent(X,Y);
    return
end

switch class(X)

    case {'sdpvar','constraint','lmi'}      
   
        if nargin > 2
            if ~isa(varargin{3},'double')
                error('Third argument in IMPLIES should be a numerical value (tolerance)');
            end
        end
        varargout{1} = setupMeta(lmi([]), mfilename,varargin{:});
        
    case 'char'        
        varargout{1} = implies_internal(varargin{3:end});
        
end

function F = constantAntecedent(X,Y)
% A bare binary expression in a constraint list only enforces Y >= 0.
% Require the selected entries to be true, just as for a symbolic X.
if isa(Y,'sdpvar')
    if numel(X)~=1 && numel(X)~=numel(Y)
        error('YALMIP:implies:SizeMismatch','Size mismatch in input arguments');
    end
    if ~any(X(:))
        F = [];
    else
        % Keep constant rows of a mixed pattern in the comparison.
        F = (Y(:)>=double(X(:)));
    end
elseif numel(X)==1
    if X
        F = Y;
    else
        F = [];
    end
elseif numel(X)==length(Y)
    if any(X(:))
        F = Y(find(X(:)));
    else
        F = [];
    end
else
    error('YALMIP:implies:SizeMismatch','Size mismatch in input arguments');
end

