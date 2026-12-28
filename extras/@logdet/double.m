function value = double(X);
%double           Overloaded

if isempty(X.cx)
    value = 0;
else
    value = double(X.cx);
end
for i = 1:length(X.P)
    if X.gain(i)==0
        continue
    end
    A = double(X.P{i});
    if any(~isfinite(A(:)))
        term = log(det(A));
    else
        % Multiplying the pivots before taking logs can overflow or
        % underflow even for a well-conditioned positive definite matrix.
        [R,p] = chol(A);
        if p==0
            term = 2*sum(log(full(diag(R))));
        else
            % Outside the positive definite domain retain the phase of
            % log(det(A)) and the value -Inf for a zero pivot.
            [~,U,P] = lu(full(A));
            d = diag(U);
            term = sum(log(abs(d)));
            if ~any(d==0) && real(det(P)*prod(sign(d)))<0
                term = term + 1i*pi;
            end
        end
    end
    value = value + X.gain(i)*term;
end
