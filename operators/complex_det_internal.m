function varargout = complex_det_internal(z,part,varargin)
% The callback sees the stacked real and imaginary parts of X(:).
if ischar(z)
    varargout{1} = [];
    varargout{2} = CreateBasicOperator('callback');
    varargout{3} = varargin{1};
else
    m = numel(z)/2;
    X = reshape(complex(z(1:m),z(m+1:end)),sqrt(m),[]);
    d = det(X);
    if part==1
        varargout{1} = real(d);
    else
        varargout{1} = imag(d);
    end
end
