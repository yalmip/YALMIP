function precalc = optimizerMonomialGroups(precalc,powers,hashCache)
% Group monomials that become identical after parameter substitution.
precalc.newmonomtable = powers;
precalc.Qmap = [];
n = size(powers,1);
if n==0
    precalc.S = sparse(0,0);
    precalc.skipped = [];
    precalc.blkOneS = sparse(1);
else
    [first,group] = groupRowsByKey(powers,powers*hashCache(1:n));
    precalc.S = sparse(group,1:n,1);
    precalc.skipped = setdiff(1:n,first);
    precalc.blkOneS = blkdiag(1,precalc.S');
end
