function [Ax,Ay,b,K] = convexhullConvex2D(x1,f1,df1,x2,f2,df2,x3,f3,df3,x4,f4,df4,x5,f5,df5)
% Tangents support the graph from below. A boundary point need not
% have a finite supporting gradient.
X = [x1 x2 x3 x4 x5];
f = [f1 f2 f3 f4 f5];
Ax = [df1 df2 df3 df4 df5]';
product = Ax.*X';
% Account for rounding in the coefficients as well as cancellation in
% the intercept. A subnormal gradient can round all the way to zero.
offset = sum(eps(abs(Ax)).*abs(X'),2)+eps(max(abs([product f']),[],2));
b = sum(product,2)-f'+8*offset;
Ay = -ones(5,1);

% A plane above all four corners bounds the graph from above.
% Compute its slopes along the two edges meeting at each corner.
width = x4-x1;
if any(width==0)
    % The two pairs of coincident corners give duplicate tangents.
    Ax = Ax([1 4 5],:);
    Ay = Ay([1 4 5]);
    b = b([1 4 5]);
end
if all(isfinite(f(1:4))) && all(isfinite(width)) && any(width>0)
    if all(width>0)
        dx = [f2-f1;f4-f3]/width(1);
        dy = [f3-f1;f4-f2]/width(2);
        % The diagonal with the larger sum forms the upper hull.
        if f1+f4 > f2+f3
            slopes = [dx flipud(dy)];
        else
            slopes = [dx dy];
        end
    else
        % Only one coordinate varies. Use the chord on this segment.
        slopes = [0 0];
        slopes(width>0) = (f4-f1)/width(width>0);
    end
    Ax = [Ax;-slopes];
    Ay = [Ay;ones(size(slopes,1),1)];
    product = slopes*X(:,1:4);
    offset = 8*eps(bsxfun(@max,abs(product),abs(f(1:4))));
    b = [b;max(bsxfun(@minus,f(1:4),product)+offset,[],2)];
end
keep = all(isfinite([Ax b]),2);
Ax = Ax(keep,:);
Ay = Ay(keep);
b = b(keep);
K.f = 0;
K.l = length(b);
