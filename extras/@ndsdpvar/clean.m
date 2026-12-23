function Y = clean(Y)
%CLEAN (overloaded)

while length(Y.dim)>2 && Y.dim(end)==1
    Y.dim(end) = [];
end
if length(Y.dim)==2
    Y = sdpvar([],[],[],[],[],[],[],struct(Y));
    Y = clean(Y);
    return
end

active = any(Y.basis,1);
index = find(active(2:end));
if isempty(index)
    Y = reshape(full(Y.basis(:,1)),Y.dim);
elseif length(index)~=length(Y.lmi_variables)
    Y.basis = Y.basis(:,[1 1+index]);
    Y.lmi_variables = Y.lmi_variables(index);
end
