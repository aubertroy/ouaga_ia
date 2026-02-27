import numpy as np
import pandas as pd
import math
from bd import connect_db, close_db, verif_db, engine_pscop, engine_close    
from ouaga_chat2 import DB_HOST, DB_NAME, DB_PASSWORD, DB_USER
from variables import column_name as column_name, database as database, host as host, password as password, \
                      primary_key as primary_key, table_name as table_name, user as user, \
                      collets as collets_table, analyses as analyses_table, arpentage as arpentage_table, \
                      sql_collets as sql_collets, sql_analyses as sql_analyses, sql_vti as sql_vti



import psycopg2
from sqlalchemy import create_engine



def midpoint_xyz(x0, y0, z0, m_de, m_a, az_deg, dip_deg):
    d = 0.5 * (m_de + m_a)

    az = math.radians(az_deg)
    dip = math.radians(dip_deg)

    dx = math.cos(abs(dip)) * math.sin(az)
    dy = math.cos(abs(dip)) * math.cos(az)
    dz = math.sin(dip)   # négatif si dip < 0

    x = x0 + d * dx
    y = y0 + d * dy
    z = z0 + d * dz

    return x, y, z

# def lecture_agregee_tables ():

#     # Lire les fichiers CSV exportés depuis la base de données
#     collets2 = pd.read_csv(COLLAR_CSV)
#     analyses2 = pd.read_csv(ASSAYS_CSV)

#     # Convertir en dictionnaire pour accès rapide par forageid
#     collets2_dict = {
#         row[COL_HOLEID]: row
#         for _, row in collets2.iterrows()
#     }

#     return collets2_dict, analyses2

points = []


# for intervalle in analyses_table:
#     collar = collets_table[intervalle.forageid]

#     x, y, z = midpoint_xyz(
#         collar.utm_east,
#         collar.utm_north,
#         collar.utm_rl,
#         intervalle.m_de,
#         intervalle.m_a,
#         intervalle.direction,
#         intervalle.pendage
#     )

#     points.append({
#         "x": x,
#         "y": y,
#         "z": z,
#         "teneur_or": intervalle.teneur_or
#     })

# Créer x,y,z,teneur_or 

def creer_points(df_raw):
    points = []

    for _, intervalle in df_raw.iterrows():
        x, y, z = midpoint_xyz(
            intervalle.utm_east,
            intervalle.utm_north,
            intervalle.utm_rl,
            intervalle.m_de,
            intervalle.m_a,
            intervalle.direction,
            intervalle.pendage
        )
        
        points.append({
            "x": x,
            "y": y,
            "z": z,
            "teneur_or": intervalle.avg
        })
    return points



engine = engine_pscop()

def lecture_pscop (requete):
    # analyses2 = pd.read_sql_query(requete, engine)
    # analyses2_dict = {
    # row['forageid']: row
    # for _, row in analyses2.iterrows()
    # }
    # print ('dict', analyses2_dict)
    return pd.read_sql_query(requete, engine)



df_raw = lecture_pscop(sql_vti)
# print (df_raw.head())
points = creer_points(df_raw)
print ('points', points[:25])


engine_close(engine)


# SQL (collets2 + analyses2)
#         ↓
# Points 3D (Xmoy, Ymoy, Zmoy, teneur)
#         ↓
# Interpolation voxel (VTI)
#         ↓
# Threshold (cutoff)
#         ↓
# Volume + tonnage


import numpy as np

def pad_bbox(xmin, xmax, ymin, ymax, zmin, zmax, dx, dy, dz):
    return (xmin - dx/2, xmax + dx/2,
            ymin - dy/2, ymax + dy/2,
            zmin - dz/2, zmax + dz/2)

def grid_centers_from_bbox(bbox, dx, dy, dz):
    xmin, xmax, ymin, ymax, zmin, zmax = bbox
    nx = int(np.ceil((xmax - xmin) / dx))
    ny = int(np.ceil((ymax - ymin) / dy))
    nz = int(np.ceil((zmax - zmin) / dz))

    xc = xmin + (np.arange(nx) + 0.5) * dx
    yc = ymin + (np.arange(ny) + 0.5) * dy
    zc = zmin + (np.arange(nz) + 0.5) * dz

    X, Y, Z = np.meshgrid(xc, yc, zc, indexing="ij")
    C = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])  # centres de cellules
    origin = (xmin, ymin, zmin)
    spacing = (dx, dy, dz)
    dims_cells = (nx, ny, nz)
    return C, origin, spacing, dims_cells
