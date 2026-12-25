function [p] = registerjacobian(p)
%REGISTERJACOBIAN Register jacobians to an expression

% Transformations can copy extra while changing the coefficients or
% monomials. Keep both with the derivative to recognize such copies.
if ~isfield(p.extra,'jacobianBasis') || ...
        ~isequal(p.extra.jacobianVariables,p.lmi_variables) || ...
        ~isequal(p.extra.jacobianBasis,p.basis)
    x = recover(differentiationVariables(p));
    p.extra.jacobian = jacobian(reshape(p,[],1),x);
    p.extra.jacobianBasis = p.basis;
    p.extra.jacobianVariables = p.lmi_variables;
end
