function slack = coneResidual(type,data)
% Minimum primal residual for a single cone or a stack of columns.
if any(isnan(data(:)))
    slack = NaN;
    return
end
switch type
    case {20,58}
        slack = inf;
        for k = 1:size(data,2)
            x = data(1,k);
            y = data(2,k);
            a = data(end,k);
            if imag(x)~=0 || imag(y)~=0 || imag(a)~=0
                slack = -inf;
                return
            end
            if x<0 || y<0
                slack = min(slack,min(x,y));
                x = max(x,0);
                y = max(y,0);
            end
            slack = min(slack,x^a*y^(1-a)-norm(data(3:end-1,k)));
        end
    case {21,22}
        % At zero scale the closure requires x <= 0 and z >= 0.
        X = reshape(data,3,[]);
        y = X(2,:);
        slack = X(3,:);
        inside = y > 0;
        slack(inside) = slack(inside)-scaledExponential(y(inside),X(1,inside)./y(inside));
        slack(y < 0 | (y == 0 & X(1,:) > 0)) = -inf;
        slack = min(slack);
end
slack = full(slack);
