function varargout = getvariables(X,whatvars)
%GETVARIABLES Returns variable indicies to variables used in a SDPVAR object
%
% i = getvariables(x)
%
% Input
%    x : SDPVAR object
% Output
%    i : DOUBLE
%
% Note : The difference compared DEPENDS is that nonlinear terms
%        are reported as separate variables.

switch nargin
    case 1
        varargout{1} = X.lmi_variables;
    case 2
        types = yalmip('variabletype');
        nonlinear = types(X.lmi_variables)~=0;
        switch whatvars
            case 'linear'
                varargout{1} = X.lmi_variables(~nonlinear);
            case 'nonlinear'
                varargout{1} = X.lmi_variables(nonlinear);
            case 'both'
                varargout{1} = X.lmi_variables(~nonlinear);
                varargout{2} = X.lmi_variables(nonlinear);
            otherwise
                error
        end
    otherwise
        error
end
