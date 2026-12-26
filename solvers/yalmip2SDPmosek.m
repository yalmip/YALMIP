function [prob,model] = yalmip2SDPmosek(model)
% Build the continuous dual, including any conic blocks before the SDP.
[model.F_struc,model.K] = addStructureBounds(model.F_struc,model.K,model.ub,model.lb);
[model,alpha] = mosekPowerConeData(model);
conesize = model.K.f+model.K.l+sum(model.K.q)+3*model.K.e+sum(model.K.p);
prob.c = model.F_struc(1:conesize,1);
prob.a = -model.F_struc(1:conesize,2:end)';
prob.blc = -model.c;
prob.buc = -model.c;
prob.blx = -inf(size(prob.a,2),1);
prob.bux = inf(size(prob.a,2),1);
top = model.K.f+model.K.l;
prob.blx(1+model.K.f:model.K.f+model.K.l) = 0;

if any(model.K.q) || model.K.e || any(model.K.p)
    prob.cones = mosekConeBlocks(model.K,alpha,top,true);
end

if any(model.K.s)
   prob = appendMosekSDPdata(model.F_struc,model.K,prob);
end
