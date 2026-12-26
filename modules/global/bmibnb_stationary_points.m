function x = bmibnb_stationary_points(stationary,L,U)
% Static data and single-output callbacks give x or [x f(x)]. For
% callbacks returning [locations,values] retain all the locations.
if isempty(stationary) || ~isscalar(L) || ~isscalar(U)
    x = [];
    return
end
if isa(stationary,'function_handle')
    x = stationary(L,U);
    if nargout(stationary)<=1 && ~isempty(x)
        x = x(1);
    end
else
    x = stationary(1);
end
x = x(isfinite(x));
