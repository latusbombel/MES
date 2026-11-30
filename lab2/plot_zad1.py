import matplotlib.pyplot as plt
import numpy as np
# import pandas as pd


try:
    data1 = np.loadtxt('./wyniki_zad1/wynik_25.txt')
except OSError:
    print("Nie znaleziono pliku 'wyniki_25.txt'")
try:
    data2 = np.loadtxt('./wyniki_zad1/wynik_50.txt')
except OSError:
    print("Nie znaleziono pliku 'wyniki_50.txt'")
try:
    data3 = np.loadtxt('./wyniki_zad1/wynik_100.txt')
except OSError:
    print("Nie znaleziono pliku 'wyniki_100.txt'")


# print(data[0])

fig, ax = plt.subplots(figsize=(6, 4))
N1 = 25
N2 = 50
N3 = 100
dx1=  1./(N1-1)
dx2 = 1./(N2-1)
dx3 = 1./(N3-1)
y1 = data1
y2 = data2
y3 = data3
x1 = np.linspace(0, 1, N1)
x2 = np.linspace(0, 1, N2)
x3 = np.linspace(0, 1, N3)
y_anal = np.sin(x3) - np.sin(1)*x3

ax.plot(x1, y1, label = 'numerical, N = 25', marker = "x")
ax.plot(x2, y2, label = 'numerical, N = 50', marker = "x")
ax.plot(x3, y3, label = 'numerical, N = 100', marker = "x")
ax.plot(x3, y_anal, label = 'analitycal')
ax.set_title("wynik")
ax.set_xlabel("x")
ax.set_ylabel("u")
ax.legend()
err1 = np.sqrt(dx1*np.sum(np.abs(data1 - (np.sin(x1) - np.sin(1)*x1))**2))
err2 = np.sqrt(dx2*np.sum(np.abs(data2 - (np.sin(x2) - np.sin(1)*x2))**2))
err3 = np.sqrt(dx3*np.sum(np.abs(data3 - (np.sin(x3) - np.sin(1)*x3))**2))
print(f"Błąd L^2 dla N=25: {err1}\n")
print(f"Błąd L^2 dla N=50: {err2}\n")
print(f"Błąd L^2 dla N=100: {err3}\n")
# plt.show()
plt.savefig("wyniki_zad1/wynik.png")