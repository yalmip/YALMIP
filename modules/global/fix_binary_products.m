function x = fix_binary_products(p,x)
if ~isempty(p.binaryProduct)
    % For a single pair, indexing a column vector with a row still
    % returns a column. Multiply the two factors explicitly.
    x(p.binaryProduct(:,1)) = x(p.binaryProduct(:,2)).*x(p.binaryProduct(:,3));
end
