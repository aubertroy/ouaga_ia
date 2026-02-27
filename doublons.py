#!/usr/bin/env python3
"""
Script pour supprimer les doublons dans PostgreSQL.
Garde les enregistrements en minuscules et supprime ceux en majuscules.
"""

import psycopg2
from psycopg2 import sql
import sys


def remove_case_duplicates(
    # host="localhost",
    host="192.168.187.80",
    database="ouaga",
    user="charles",
    password="stereo",
    table_name="analyses2",
    column_name="echnid",
    primary_key="echnid"
):
    """
    Supprime les doublons où la seule différence est la casse.
    Garde la version en minuscules, supprime celle en majuscules.
    
    Args:
        host: Hôte PostgreSQL
        database: Nom de la base de données
        user: Utilisateur PostgreSQL
        password: Mot de passe
        table_name: Nom de la table
        column_name: Nom de la colonne à vérifier
        primary_key: Nom de la clé primaire
    """
    
    conn = None
    cursor = None
    
    try:
        # Connexion à la base de données
        print(f"Connexion à la base de données {database}...")
        conn = psycopg2.connect(
            host=host,
            database=database,
            user=user,
            password=password
        )
        cursor = conn.cursor()
        
        # Requête pour identifier les doublons
        # On cherche les paires où la version lowercase existe
        query_find_duplicates = sql.SQL("""
            WITH duplicates AS (
                SELECT 
                    {pk},
                    {col},
                    LOWER({col}) as lower_val,
                    CASE 
                        WHEN {col} = LOWER({col}) THEN 'keep'
                        ELSE 'delete'
                    END as action
                FROM {table}
            ),
            groups AS (
                SELECT 
                    lower_val,
                    COUNT(*) as count,
                    COUNT(*) FILTER (WHERE action = 'keep') as has_lowercase
                FROM duplicates
                GROUP BY lower_val
                HAVING COUNT(*) > 1
            )
            SELECT 
                d.{pk},
                d.{col},
                d.action
            FROM duplicates d
            INNER JOIN groups g ON d.lower_val = g.lower_val
            WHERE d.action = 'delete' AND g.has_lowercase > 0
            ORDER BY d.lower_val, d.{pk}
        """).format(
            table=sql.Identifier(table_name),
            col=sql.Identifier(column_name),
            pk=sql.Identifier(primary_key)
        )
        
        print(f"\nRecherche des doublons dans {table_name}.{column_name}...")
        cursor.execute(query_find_duplicates)
        duplicates = cursor.fetchall()
        
        if not duplicates:
            print("✅ Aucun doublon trouvé.")
            return
        
        print(f"\n⚠️  {len(duplicates)} enregistrement(s) en doublon trouvé(s):")
        for pk_val, col_val, action in duplicates:
            print(f"  - {primary_key}={pk_val}, {column_name}='{col_val}' (sera supprimé)")
        
        # Demander confirmation
        response = input("\nVoulez-vous supprimer ces doublons ? (oui/non): ")
        if response.lower() not in ['oui', 'o', 'yes', 'y']:
            print("Opération annulée.")
            return
        
        # Supprimer les doublons
        ids_to_delete = [row[0] for row in duplicates]
        
        query_delete = sql.SQL("""
            DELETE FROM {table}
            WHERE {pk} = ANY(%s)
        """).format(
            table=sql.Identifier(table_name),
            pk=sql.Identifier(primary_key)
        )
        
        cursor.execute(query_delete, (ids_to_delete,))
        deleted_count = cursor.rowcount
        
        # Commit
        conn.commit()
        print(f"\n✅ {deleted_count} enregistrement(s) supprimé(s) avec succès.")
        
    except psycopg2.Error as e:
        if conn:
            conn.rollback()
        print(f"\n❌ Erreur PostgreSQL: {e}")
        sys.exit(1)
        
    except Exception as e:
        if conn:
            conn.rollback()
        print(f"\n❌ Erreur: {e}")
        sys.exit(1)
        
    finally:
        if cursor:
            cursor.close()
        if conn:
            conn.close()
            print("Connexion fermée.")


def preview_duplicates(
    host="localhost",
    database="your_database",
    user="your_user",
    password="your_password",
    table_name="your_table",
    column_name="your_column",
    primary_key="id"
):
    """
    Prévisualise les doublons sans les supprimer.
    """
    
    try:
        conn = psycopg2.connect(
            host=host,
            database=database,
            user=user,
            password=password
        )
        cursor = conn.cursor()
        
        query = sql.SQL("""
            SELECT 
                {col},
                COUNT(*) as total,
                COUNT(*) FILTER (WHERE {col} = LOWER({col})) as lowercase_count,
                COUNT(*) FILTER (WHERE {col} != LOWER({col})) as uppercase_count
            FROM {table}
            GROUP BY LOWER({col})
            HAVING COUNT(*) > 1
            ORDER BY total DESC, LOWER({col})
        """).format(
            table=sql.Identifier(table_name),
            col=sql.Identifier(column_name)
        )
        
        cursor.execute(query)
        results = cursor.fetchall()
        
        print(f"\n📊 Aperçu des doublons dans {table_name}.{column_name}:")
        print(f"{'Valeur':<30} {'Total':<10} {'Minuscule':<12} {'Majuscule':<12}")
        print("-" * 64)
        
        for val, total, lower_count, upper_count in results:
            print(f"{val:<30} {total:<10} {lower_count:<12} {upper_count:<12}")
        
        cursor.close()
        conn.close()
        
    except Exception as e:
        print(f"❌ Erreur: {e}")
        sys.exit(1)


if __name__ == "__main__":
    # Configuration - MODIFIEZ CES VALEURS
    CONFIG = {
        "host": "localhost",
        "database": "ouaga_db",  # Votre base de données
        "user": "postgres",      # Votre utilisateur
        "password": "votre_mot_de_passe",  # Votre mot de passe
        "table_name": "vw_teneurs_au",  # Votre table
        "column_name": "nom_colonne",   # La colonne à vérifier
        "primary_key": "id"  # Clé primaire de la table
    }
    
    print("=" * 64)
    print("NETTOYAGE DES DOUBLONS - POSTGRESQL")
    print("=" * 64)
    
    # Afficher d'abord un aperçu
    print("\n1. Aperçu des doublons:")
    preview_duplicates(**CONFIG)
    
    print("\n" + "=" * 64)
    print("2. Suppression des doublons:")
    
    # Supprimer les doublons
    remove_case_duplicates(**CONFIG)
