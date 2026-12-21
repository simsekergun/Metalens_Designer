function F = fs_farfield(S, p, rhat)
%% FS_FARFIELD 
% Far-field amplitude of the induced dipoles in the homogeneous background.
%
%   F = fs_farfield(S, p, rhat)
%
%   The scattered field far away in direction rhat is E(R rhat) ~ F exp(-1i k R) / R,
%
%     F = k^2 / (4 pi eps_b) * sum_j (I - rhat rhat^T) p_j exp(+1i k rhat . r_j).
%
%   p    - 3 x Na dipole moments (fs_dda_solve).
%   rhat - 3 x Nd unit vectors.  F - 3 x Nd [V].

    k = S.kb;
    F = zeros(3, size(rhat, 2));
    for q = 1:size(rhat, 2)
        n = rhat(:, q) / norm(rhat(:, q));
        ps = p * exp(1i * k * (S.r * n));           % 3 x 1, sum of phased dipoles
        F(:, q) = k^2 / (4 * pi * S.eps_b) * (ps - n * (n.' * ps));
    end
end
