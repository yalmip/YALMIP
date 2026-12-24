function op = hyperbolicPoleOperator(f,gap)
% coth, csch and acsch decrease on either side of zero. For acoth
% the same two branches end at -1 and 1, with no real values between.
op = CreateBasicOperator('callback');
op.monotonicity = @(xL,xU)monotonicity(gap,xL,xU);
op.inflection = [-inf -1 0 1];
op.bounds = @(xL,xU)bounds(f,gap,xL,xU);
op.inversebounds = @(fL,fU,xL,xU)inversebounds(f,gap,fL,fU,xL,xU);
if gap==0
    op.singularity = [0 -inf inf];
else
    op.forbidden = [-gap gap];
    op.singularity = [-gap -inf nan gap nan inf];
end

function mono = monotonicity(gap,xL,xU)
if xU<=-gap || xL>=gap
    mono = 'decreasing';
else
    mono = 'none';
end

function [L,U] = bounds(f,gap,xL,xU)
% Use the limit from inside the box. Evaluating f(0) directly would
% give +Inf as a lower bound on the entire negative branch.
L = -inf;
U = inf;
if xL>=-gap && xU<=gap
    L = inf;
    U = -inf;
elseif xL>=-gap
    L = f(xU);
    if xL>gap
        U = f(xL);
    end
elseif xU<=gap
    U = f(xL);
    if xU < -gap
        L = f(xU);
    end
end

function [xL,xU] = inversebounds(f,gap,fL,fU,xL,xU)
% The two branch images are (-Inf,f(xL)] and [f(xU),Inf).
if xL < -gap && xU > gap
    if fL>f(xL)
        xL = gap;
        if fU<f(xU)
            xL = inf;
            xU = -inf;
        end
    elseif fU<f(xU)
        xU = -gap;
    end
end
