function salida = std_DML(W,theta0,eta)
 
psi_a = psi_a_LATE(W,eta);
psi_b = psi_b_LATE(W,eta);

m_vec = psi_b - theta0*psi_a;

aux1 = mean(psi_a);
aux2 = mean(m_vec.^2);

salida = aux2/(aux1^2);

salida = sqrt(salida);

end