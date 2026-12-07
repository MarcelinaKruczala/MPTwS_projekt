from collections import namedtuple
import pint

ureg = pint.UnitRegistry()
ureg.define("CFU = [bacteria]") #definicja jednostki CFU (Colony Forming Units), to określa liczbę jednostek tworzących kolonię

RiverParams = namedtuple(
    "RiverParams",
    ["L_in", "L_out", "A", "U", "D"]
)

BacteriaParams = namedtuple(
    "BacteriaParams",
    ["k_d", "k_s", "initial_load"] #k_d - stała zanika bez obecności uv, k_s - stała zaniku w uv, initial_load - początkowe stężenie wrzucone do wody
)

WaterNorms = namedtuple(
    "WaterNorms",
    ["excellent", "sufficient"]
)

# parametry z ćwiczenia 4
RIVER = RiverParams(
    L_in=200.0 * ureg.meter, #odległość przed punktem zrzutu
    L_out=10000.0 * ureg.meter, #długość badanego odcinka rzeki 
    A=21.0 * ureg.meter**2, #pole przekroju poprzecznego
    U=0.37 * ureg.meter / ureg.second, #średnia prędkość przepływu
    D=3.5 * ureg.meter**2 / ureg.second, #współczynnik dyspersji podłużnej
)

ECOLI = BacteriaParams(
    k_d=0.8 / ureg.day, #stała zaniku w ciemności
    k_s=1.0 * ureg.meter**2 / ureg.megajoule, #wrażliwość na promieniowanie słoneczne
    initial_load=1.0e12 * ureg.CFU, #ładunek bakterii w awaryjnym zrzucie
)

NORMS = WaterNorms(
    excellent=500.0 * ureg.CFU / (100 * ureg.milliliter), #norma określająca wodę o doskonałej jakości
    sufficient=900.0 * ureg.CFU / (100 * ureg.milliliter), #norma określająca max dopuszczalą wartość
)