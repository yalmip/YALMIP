function p = degreduce(p,d)
%DEGREDUCE Remove monomials of total degree greater than d.

if islinear(p) && d>=1
    return
end
mt = yalmip('monomtable');
remove = find(sum(mt(p.lmi_variables,:),2)>d);
if ~isempty(remove)
    p.basis(:,1+remove) = 0;
    p.conicinfo = [0 0];
    p = clean(p);
end
