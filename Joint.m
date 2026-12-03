classdef Joint < handle
    properties 
        body_a
        body_b
        anchor_a
        anchor_b
        stiffness
        damping
        break_force
        broken = false
        current_force
    end
    methods 
        function obj = Joint(ba,bb,aa,ab,s,c,bf) 
            obj.body_a = ba; obj.body_b = bb;
            obj.anchor_a = aa; obj.anchor_b = ab;
            obj.stiffness = s;
            obj.damping = c;
            obj.break_force = bf;
        end
    end
end