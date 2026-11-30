import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import simpson


n_values = [2, 4, 6, 8, 10, 12]
D_n_values = []

for n in n_values:
    data_n = np.loadtxt(f'u_{n}.dat')
    data_prev = np.loadtxt(f'u_{n-2}.dat')
    
    x = data_n[:, 1]
    u_n = data_n[:, 2]
    u_prev = data_prev[:, 2]
    
    integrand = (u_n - u_prev)**2
    
    integral = simpson(y=integrand, x=x)
    
    D_n = np.sqrt(integral)
    D_n_values.append(D_n)


plt.figure(figsize=(8, 5))


plt.semilogy(n_values, D_n_values, marker='o', linestyle='-', color='b', linewidth=2, markersize=8)

plt.title(r'Miara zmiany rozwiązania $D_n = \left[ \int_{-1}^{1} (u_n(x) - u_{n-2}(x))^2 dx \right]^{1/2}$')
plt.xlabel('n (Liczba funkcji bazowych)')
plt.ylabel(r'$D_n$')


plt.grid(True, which="both", linestyle='--', alpha=0.7)
plt.xticks(n_values)


plt.tight_layout()
plt.savefig('D_n_convergence.png', dpi=300)
plt.show()