"""
Script simple pour exporter les drill holes depuis PostgreSQL vers CSV
"""
from ouaga_chat import export_drill_holes_to_csv

if __name__ == "__main__":
    # Exporter toutes les données de forages
    export_drill_holes_to_csv("drill_holes.csv")
