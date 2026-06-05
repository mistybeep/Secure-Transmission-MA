classdef optim_disc < handle
    properties
        dataset; Pt; N; M; MP; R; K; 
        Q1; Q2; DeltaJam; DeltaEve; 
        XiUser; XiJam; XiEve; 
        tPos; rPos; v; w; 
        rhoSize; lambda; p; sigma2;
    end
    
    methods (Access = public)
        function obj = optim_disc(dataset, Pt, N, M, MP, R, K, Q1, Q2, ...
                                  DeltaJam, DeltaEve, XiUser, XiJam, XiEve, ...
                                  tPos, rPos, v, w, rhoSize, lambda, p, sigma2)
            
            obj.dataset = dataset;
            obj.Pt = Pt;      obj.N = N;        obj.M = M; 
            obj.MP = MP;      obj.R = R;        obj.K = K; 
            obj.Q1 = Q1;      obj.Q2 = Q2;      
            obj.DeltaJam = DeltaJam;  obj.DeltaEve = DeltaEve; 
            obj.XiUser = XiUser;      obj.XiJam = XiJam;      obj.XiEve = XiEve;
            obj.tPos = tPos;          obj.rPos = rPos; 
            obj.v = v;                obj.w = w; 
            obj.rhoSize = rhoSize;    obj.lambda = lambda; 
            obj.p = p;                obj.sigma2 = sigma2;
        end
        function [rate, w, v, tPos, rPos] = runopt(obj)
            [rate, w, v, tPos, rPos] = optim_overall(obj);
        end
    end
end