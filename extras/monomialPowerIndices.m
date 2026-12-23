function ids = monomialPowerIndices(variables,d)
% Register the distinct monomials obtained by raising each entry to d.
% The callers handle d == 0 separately, so a nonzero exponent cannot vanish.
[mt,types,hashes,hash] = yalmip('monomtable');
base = mt(variables,:);
powers = base*d;
if nnz(powers) ~= nnz(base) || any(~isfinite(nonzeros(powers)))
    error('YALMIP:PowerOutOfRange','A monomial exponent is outside the representable range.');
end
keys = powers*hash;
[ids,keep] = matchMonomialRows(mt,hashes,powers,keys);
if ~isempty(keep)
    added = powers(keep,:);
    yalmip('setmonomtable',[mt;added],[types newvariabletypegen(added)],...
        [hashes;keys(keep)],hash);
end
