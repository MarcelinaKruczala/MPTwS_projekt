import urllib.request
import json
import pandas as pd

def fetch_solar_day(date_str: str, lat: float = 50.06, lon: float = 19.94) -> pd.Series:
    """Pobiera godzinowe promieniowanie słoneczne [W/m^2] z archiwum Open-Meteo."""
    url = (
        f"https://archive-api.open-meteo.com/v1/archive?"
        f"latitude={lat}&longitude={lon}"
        f"&start_date={date_str}&end_date={date_str}"
        f"&hourly=shortwave_radiation&timezone=Europe%2FWarsaw"
    )
    with urllib.request.urlopen(url) as response:
        data = json.loads(response.read().decode())
    return pd.Series(data["hourly"]["shortwave_radiation"])

if __name__ == "__main__":
    df = pd.DataFrame({
        "hour": range(24),
        "I_sunny_Wm2": fetch_solar_day("2024-07-15"),   # słoneczny lipiec
        "I_cloudy_Wm2": fetch_solar_day("2024-11-15"),  # pochmurny listopad
        "I_night_Wm2": [0.0] * 24,                      # scenariusz nocny (brak słońca)
    })
    df.to_csv("data/solar_radiation.csv", index=False)
    print("Zapisano dane do data/solar_radiation.csv:")
    print(df.head(15))