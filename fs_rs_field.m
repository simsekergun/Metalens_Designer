function E = fs_rs_field(D, Clam, lam, xo, yo, zo)
%% FS_RS_FIELD 
% Field behind a metalens by the Rayleigh-Sommerfeld sum of its elements.
%
%   E = fs_rs_field(D, Clam, lam, xo, yo, zo)
%
%   D    - layout (fs_design); Clam - ne x 1 element amplitudes at lam [m].
%   xo, yo, zo - observation points (any shape, same size) [m].
%   E    - complex field at the points (column vector), same model as fs_focus.


    ch = 2000; % use a smaller integer for a higher resolution

    k = 2 * pi / lam;
    a = Clam(D.el) .* exp(1i * D.two_alpha);
    xo = xo(:); 
    yo = yo(:); 
    zo = zo(:);
    E = zeros(numel(xo), 1);
    
    for s = 1:ch:numel(D.X)
        k2 = s:min(s + ch - 1, numel(D.X));
        R = sqrt((xo - D.X(k2).').^2 + (yo - D.Y(k2).').^2 + zo.^2);
        E = E + (exp(-1i * k * R) .* (zo ./ R) ./ R) * a(k2);
    end
end
