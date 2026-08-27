% Solve: 2x + 3y = 8  and  x - y = 1
syms x y
eq1 = 2*x + 3*y == 8;
eq2 = x - y == 1;
sol = solve([eq1, eq2], [x, y]);
fprintf('x = %g, y = %g\n', double(sol.x), double(sol.y));