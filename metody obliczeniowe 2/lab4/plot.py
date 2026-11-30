import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import os

num_states = 6
# Teoretyczne wartości dokładne: En = hbar * omega * (n + 0.5)
E_exact = [10.0 * (n + 0.5) for n in range(num_states)]

print("="*85)
print("             ZADANIE 4: ANALIZA DLA PRZEDZIAŁU [-80, 80] nm (N=48)")
print("="*85)

# 1. Wczytanie i wypisanie wyników w postaci tabeli
try:
    with open("tabela_energii_2.csv", "r") as f:
        for line in f:
            vals = [float(x) for x in line.strip().split(",") if x]
            vals = np.array(vals)
            # Filtrujemy sztuczne energie brzegowe z macierzy
            physical_vals = vals[vals > 0.1]
            if len(physical_vals) >= num_states:
                energies = physical_vals[:num_states]
                break
                
    data = {
        "Stan n": range(num_states),
        "E_dokładne [meV]": E_exact,
        "E_MES [-80, 80] [meV]": np.round(energies, 4),
        "Błąd [meV]": np.round(np.abs(energies - E_exact), 4)
    }
    df_table = pd.DataFrame(data)
    
    # Wyświetlenie tabeli w konsoli
    print(df_table.to_string(index=False))
    
    # ZAPIS DO PLIKU CSV
    nazwa_pliku = "tabela_porownawcza2.csv"
    df_table.to_csv(nazwa_pliku, index=False)
    print(f"\n[INFO] Tabela została pomyślnie zapisana do pliku: {nazwa_pliku}\n")
    
    print("-" * 85)
    print("="*85 + "\n")
    
except Exception as e:
    print(f"Napotkano problem z wczytywaniem tabela_energii_2.csv: {e}")

# 2. Rysowanie funkcji własnych z pliku psi_dense2_48.csv
try:
    df_psi = pd.read_csv("psi_dense2_48.csv")
    x = df_psi['x'].values
    
    plt.figure(figsize=(10, 6))
    for k in range(num_states):
        plt.plot(x, df_psi[f'psi_{k}'], label=f'Stan n={k}')
        
    plt.title('Funkcje własne oscylatora dla przedziału [-80, 80] nm (N=48)')
    plt.xlabel('x [nm]')
    plt.ylabel(r'$\psi(x)$')
    plt.legend(loc='upper right')
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.savefig('f_wlasne.png')

except Exception as e:
    print(f"Błąd wczytywania/rysowania pliku psi_dense2_48.csv: {e}")

# 3. Opcjonalne rysowanie pochodnych (jeśli plik został wygenerowany)
if os.path.exists("dpsi_dense2_48.csv"):
    try:
        df_dpsi = pd.read_csv("dpsi_dense2_48.csv")
        x_dpsi = df_dpsi['x'].values
        
        plt.figure(figsize=(10, 6))
        for k in range(num_states):
            plt.plot(x_dpsi, df_dpsi[f'dpsi_{k}'], label=f'Stan n={k}')
            
        plt.title('Pierwsze pochodne funkcji dla przedziału [-80, 80] nm (N=48)')
        plt.xlabel('x [nm]')
        plt.ylabel(r'$\frac{d\psi(x)}{dx}$')
        plt.legend(loc='upper right')
        plt.grid(True, linestyle='--', alpha=0.6)
        plt.tight_layout()
        plt.savefig('pochodna.png')
    except Exception as e:
        print(f"Błąd rysowania dpsi_dense2_48.csv: {e}")