n = 10;
y = zeros(1, n);
for i = 1:n
    y(i) = rand();
end
plot(1:n, y, '-o')
xlabel('Trial number')
ylabel('Random value')
title('10 Random Numbers')