function [g,geq,dg,dgeq,xevaled] = fmincon_con_liftlayer(x,model,~)

if ~isempty(model.lift)
    xlift = zeros(length(model.linearindicies),1);
    xlift(model.lift.linearIndex) = x;
    xlift(model.lift.liftedIndex) = model.lift.d + model.lift.T*x;
    x = xlift;
end
% The optional objective evaluation can be empty or omit nonlinear terms.
% Let the kernel reuse the complete evaluation cached for this point.
% SDP values can be reordered when matching eigenvalue gradients. Keep
% that path intact even when the solver only requests constraint values.
if nargout<=2 && ~any(model.K.s)
    [g,geq] = fmincon_con(x,model);
    return
end
[g,geq,dg,dgeq,xevaled] = fmincon_con(x,model);
if ~isempty(model.lift)
    if ~isempty(dg)
        dg = dg(model.lift.linearIndex,:) + model.lift.T'*dg(model.lift.liftedIndex,:);
    end
    if ~isempty(dgeq)
        dgeq = dgeq(model.lift.linearIndex,:) + model.lift.T'*dgeq(model.lift.liftedIndex,:);
    end
end
