CXX      = g++
CXXFLAGS = -std=c++17 -O2 -Wall

COMMON_OBJ = gauss_leg.o functions.o

# Znajdź pierwszego dostępnego Pythona
PYTHON := $(firstword $(shell where python 2>NUL) $(shell where python3 2>NUL) python)

.PHONY: all run clean

all: zad1 zad2

gauss_leg.o: gauss_leg.cpp gauss_leg.h
	$(CXX) $(CXXFLAGS) -c gauss_leg.cpp -o gauss_leg.o

functions.o: functions.cpp functions.h
	$(CXX) $(CXXFLAGS) -c functions.cpp -o functions.o

zad1: zad1.cpp $(COMMON_OBJ)
	$(CXX) $(CXXFLAGS) zad1.cpp $(COMMON_OBJ) -o zad1

zad2: zad2.cpp $(COMMON_OBJ)
	$(CXX) $(CXXFLAGS) zad2.cpp $(COMMON_OBJ) -o zad2

run: all
	@echo "=== Zadanie 1 ==="
	./zad1
	@echo ""
	@echo "=== Zadanie 2 ==="
	./zad2
	@echo ""
	@echo "=== Sprawdzanie zaleznosci Python ==="
	-"$(PYTHON)" -m pip install matplotlib numpy --quiet
	@echo ""
	@echo "=== Generowanie wykresow (może chwile potrwać) ==="
	-"$(PYTHON)" plot_zad1.py
	-"$(PYTHON)" plot_zad2.py
	@echo "=== Gotowe! Wyniki w wyniki_zad1/ i wyniki_zad2/ ==="

clean:
	rm -f *.o zad1 zad2
	rm -rf wyniki_zad1/ wyniki_zad2/