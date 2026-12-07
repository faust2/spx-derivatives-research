
# Repository layout: allow direct script execution as well as package imports.
from pathlib import Path as _LayoutPath
import sys as _layout_sys
_ROOT = _LayoutPath(__file__).resolve().parents[1]
if str(_ROOT) not in _layout_sys.path:
    _layout_sys.path.insert(0, str(_ROOT))

from datetime import date
from getpass import getpass
from pathlib import Path
from thetadata import ThetaClient

client = ThetaClient(
    email=input("ThetaData email: ").strip(),
    password=getpass("ThetaData password: "),
)
day = date(2026, 11, 16)
output = _ROOT / "data" / "theta_probe"
output.mkdir(exist_ok=True)

requests = [
    ("spx_options", client.option_history_eod, {"symbol": "SPX", "expiration": "*"}),
    ("spx_index", client.index_history_eod, {"symbol": "SPX"}),
    ("spy_shares", client.stock_history_eod, {"symbol": "SPY"}),
]
for name, fetch, settings in requests:
    try:
        data = fetch(start_date=day, end_date=day, **settings)
        data.write_csv(output / f"{name}.csv")
        print(f"{name}: {len(data)} rows; columns: {', '.join(data.columns)}")
    except Exception as error:
        print(f"{name}: {type(error).__name__}: {error}")
