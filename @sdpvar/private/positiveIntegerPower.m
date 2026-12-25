function y = positiveIntegerPower(x,d,multiply)
% Square each power of two once and accumulate the selected factors.
d = double(d);
y = [];
while d > 1
    if rem(d,2)
        if isempty(y)
            y = x;
        else
            y = multiply(y,x);
        end
    end
    x = multiply(x,x);
    d = floor(d/2);
end
if isempty(y)
    y = x;
else
    y = multiply(y,x);
end
