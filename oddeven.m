a = input('Enter first number: ');
b = input('Enter second number: ');
result = oddEvenOp(a, b);
disp(result)

function out = oddEvenOp(a, b)
    aOdd = mod(a, 2) ~= 0;
    bOdd = mod(b, 2) ~= 0;
    if aOdd && bOdd
        out = a + b;
    elseif ~aOdd && ~bOdd
        out = max(a, b) - min(a, b);
    else
        out = a * b;
    end
end