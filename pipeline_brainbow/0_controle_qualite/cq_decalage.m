function [s, force] = cq_decalage(a, b)
%CQ_DECALAGE  Décalage [dx dy] de a par rapport à b (corrélation de phase).
a = a - mean(a(:)); b = b - mean(b(:));
X = fft2(a) .* conj(fft2(b)); X = X ./ max(abs(X), eps);
K = real(ifft2(X)); [force, i] = max(K(:)); [dy, dx] = ind2sub(size(K), i); n = size(K);
s = [mod(dx - 1 + floor(n(2)/2), n(2)) - floor(n(2)/2), mod(dy - 1 + floor(n(1)/2), n(1)) - floor(n(1)/2)];
end
