%% Define HCW matrices

syms n

A = [...
    0,0,0,1,0,0;
    0,0,0,0,1,0;
    0,0,0,0,0,1;
    3*n^2,0,0,0,2*n,0;
    0,0,0,-2*n,0,0;
    0,0,-n^2,0,0,0];

B = [zeros(3,3);eye(3)];

%% Build controllability matrix

% Build controllability matrix [B, A*B, A^2*B, ..., A^(n-1)*B]
d = size(A, 1);
Co = B;
for k = 1:(d-1)
    Co = [Co, (A^k) * B];
end

% Simplify symbolic expressions
Co = simplify(Co);

%% Check rank for non-zero N

[A,B,C,D] = linearStateSpace(1);
rank(ctrb(A,B))
