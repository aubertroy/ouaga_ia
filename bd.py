import os
import sys
import numpy as np
import pandas as pd

import psycopg2
from psycopg2 import sql
from sqlalchemy import create_engine
from variables import *
import variables

# https://opengeostat.github.io/pygslib/Tutorial.html

#datase 
host="192.168.187.80"
database="ouaga"
user="charles"
password="stereo"
table_name="public.lefa_selection"
column_name="jeux"
primary_key="id2"


OUTPUT_DIR = "outputs"
table_name="public.lefa_selection"

def engine_pscop():
    uri = f"postgresql+psycopg2://{user}:{password}@{host}/{database}"
    engine = create_engine(uri)
    return engine

def engine_close(engine):
    engine.dispose()
    print("Engine closed.")
    return

def connect_db():

    try:
            # Connexion à la base de données
            print(f"Connexion à la base de données {database}...")
            conn = psycopg2.connect(
                host=variables.host,
                database=variables.database,
                user=variables.user,
                password=variables.password
            )
            cursor = conn.cursor()
            print("Connexion réussie.")
            return conn, cursor
    except Exception as e:
            print(f"Erreur de connexion à la base de données: {e}")
            sys.exit(1) 

def verif_db(conn, cursor):
    sql_query = f'''
          select m_de, m_a, teneur_or, direction, pendage, 
          utm_east, utm_north, utm_rl 
          from {table_name} 
          where forageid = 'SK10_6'
          and echnid = 'SK10_6_2'
          '''
    cursor.execute(sql_query)
    results = cursor.fetchall()
    print (results[0][5])
    return results

def close_db(conn, cursor):
    cursor.close()
    conn.close()
    print("Connexion à la base de données fermée.")
    return

def lit_forages (requete_sql, cursor):
    conn, cursor= connect_db()

    cursor.execute(requete_sql)
    results = cursor.fetchall()
    
    # Récupérer les noms des colonnes
    column_names = [desc[0] for desc in cursor.description]
        
        # Conversion en DataFrame pandas
    df = pd.DataFrame(results, columns=column_names)
    print (df.head())
    return df, column_names    

def export_drill_holes_to_csv(df, column_names):
  
    try:
       
        
        
        # Créer le répertoire de sortie si nécessaire
        os.makedirs(OUTPUT_DIR, exist_ok=True)
        
        # Chemin complet du fichier de sortie
        output_path = os.path.join(OUTPUT_DIR, "lefa_selection.csv")
        
        # Sauvegarder en CSV
        df.to_csv(output_path, index=False, encoding='utf-8')
        
        print(f"✓ Exportation réussie: {len(df)} lignes sauvegardées dans {output_path}")
        print(f"Colonnes: {', '.join(column_names)}")
        
        return output_path
        
    except Exception as e:
        print(f"Erreur lors de l'exportation: {e}")
        raise


def main():
    # Exemple de requête SQL pour exporter toutes les données de forages
    conn, cursor = connect_db()
    verif_db(conn, cursor)
    
    requete_sql = f'''
          select m_de, m_a, teneur_or, direction, pendage, 
          utm_east, utm_north, utm_rl 
          from {variables.table_name} 
         '''    
    df, column_names = lit_forages (requete_sql, cursor)
    
    export_drill_holes_to_csv(df, column_names)    
    close_db(conn, cursor)

if __name__ == "__main__":
    main()


    