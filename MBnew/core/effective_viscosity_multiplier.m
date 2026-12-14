function m = effective_viscosity_multiplier(a)
% takes in the 'a' variable defined in MolacekBush2013b (A21) and returns
% what you have to multiply the true Ohnesorge number by to effective 
% Ohnesorge number
    p = [1, 8*a, 2+24*a^2, 8*a+16*a^3, 1+8*a^2];
    rs = roots(p);
    largest_reals = sort(rs, 'descend', 'ComparisonMethod', 'real');
    two_largest_reals = largest_reals(1:2);
    % root_mu = mean(real(two_largest_reals));
    % gap_over_2 = (two_largest_reals(2)-two_largest_reals(1))/2;
    % c2 = root_mu^2;
    % disp(c2)
    % c1 = -1;
    % c0 = real(-gap_over_2^2);
    % A = real((-c1-sqrt(c1^2-4*c2*c0))/(2*c2));
    % m = real(-root_mu*A)/a;

    m=-(1/two_largest_reals(1)+1/two_largest_reals(2))/(2*a);