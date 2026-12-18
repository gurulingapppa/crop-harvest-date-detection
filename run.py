"""
Command-line entry point.

    export GEE_PROJECT="your-cloud-project-id"
    python run.py --aoi aois/sangrur_punjab.geojson --season 2025 --out outputs/sangrur_2025
"""
import argparse
import json

from harvestdate import pipeline


def main():
    p = argparse.ArgumentParser(description="Rabi harvest-date detection from Sentinel-2 NDVI")
    p.add_argument("--aoi", required=True, help="AOI polygon (GeoJSON / shapefile)")
    p.add_argument("--season", type=int, default=2025,
                   help="harvest year: 2025 = Rabi 2024-25 (Nov 2024 - May 2025)")
    p.add_argument("--out", default="outputs/run")
    p.add_argument("--fields", help="optional field polygons; default is a square grid")
    p.add_argument("--no-dw", action="store_true", help="skip the Dynamic World cross-check")
    p.add_argument("--no-figures", action="store_true")
    a = p.parse_args()
    s = pipeline.run(a.aoi, a.season, a.out, a.fields, with_dw=not a.no_dw,
                     make_figures=not a.no_figures)
    print(json.dumps(s, indent=2))


if __name__ == "__main__":
    main()
