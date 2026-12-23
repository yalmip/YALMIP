function ids = monomialPowerIndices(variables,d)
% Register the distinct monomials obtained by raising each entry to d.
% The callers handle d == 0 separately, so a nonzero exponent cannot vanish.
[mt,types,hashes,hash] = yalmip('monomtable');
base = mt(variables,:);
powers = base*d;
if nnz(powers) ~= nnz(base) || any(~isfinite(nonzeros(powers)))
    error('YALMIP:PowerOutOfRange','A monomial exponent is outside the representable range.');
end
if d~=fix(d) && any(types(variables)~=0)
    % A fractional power applies to the whole product. Even exponents
    % allow an exact simplification, but taking the root of a square
    % yields the magnitude of the signed monomial.
    evenBase = ~any(base/2~=fix(base/2),2);
    integral = ~any(powers~=fix(powers),2);
    kind = types(variables);
    lift = kind(:)~=0 & ~(evenBase & integral);
    magnitude = evenBase & integral & any(powers/2~=fix(powers/2),2);
    if any(lift)
        % Keep the original grouping for products of unknown sign and
        % nonintegral results. The auxiliary represents the complete base.
        ids = zeros(1,numel(variables));
        if any(~lift)
            ids(~lift) = monomialPowerIndices(variables(~lift),d);
        end
        for k = find(lift(:))'
            t = yalmip('define','mpower_internal',recover(variables(k)));
            ids(k) = monomialPowerIndices(getvariables(t),d);
        end
        return
    end
else
    magnitude = [];
end
keys = powers*hash;
[ids,keep] = matchMonomialRows(mt,hashes,powers,keys);
if ~isempty(keep)
    added = powers(keep,:);
    yalmip('setmonomtable',[mt;added],[types newvariabletypegen(added)],...
        [hashes;keys(keep)],hash);
end
for k = find(magnitude(:))'
    ids(k) = getvariables(abs(recover(ids(k))));
end
