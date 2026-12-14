function M=calc_M(Phi_vec)
%-----------------------------------
% calculate markov matrix
plus_to_minus=0;
plus_to_plus=0;
minus_to_plus=0;
minus_to_minus=0;
for i=2:length(Phi_vec)
    if Phi_vec(i-1)>pi % plus state now
        if Phi_vec(i)>pi
            plus_to_plus=plus_to_plus+1;
        else
            plus_to_minus=plus_to_minus+1;
        end
    else % minus state now
        if Phi_vec(i)>pi
            minus_to_plus=minus_to_plus+1;
        else
            minus_to_minus=minus_to_minus+1;
        end
    end
end
plus=sum(Phi_vec>pi);
minus=sum(Phi_vec<=pi)-1;

M=[plus_to_plus./plus plus_to_minus./plus; minus_to_plus./minus minus_to_minus./minus];

end