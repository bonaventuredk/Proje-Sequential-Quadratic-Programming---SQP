function [f, c] = fc_MHW4D(x)
    x1 = x(1); x2 = x(2); x3 = x(3); x4 = x(4); x5 = x(5); 
    f = (x1 - 1)^2 + (x1 - x2)^2 + (x2 - x3)^3 + (x3 - x4)^4 + (x4 - x5)^4;
    c1 = x1 + x2^2 + x3^2 - 3*sqrt(2) - 2;
    c2 = x2 - x3^2 + x4 - 2*sqrt(2) + 2;
    c3 = x1 * x5 - 2;
    c = [c1; c2; c3];
end
