@echo off
rem  Copyright (C) 2026 HJimmyK (Jericho Knox)
rem
rem  This file is part of LMMP.
rem
rem  LMMP is free software: you can redistribute it and/or modify it
rem  under the terms of the GNU Lesser General Public License as
rem  published by the Free Software Foundation; either version 3 of
rem  the License, or (at your option) any later version.
rem
rem  This library is distributed in the hope that it will be useful,
rem  but WITHOUT ANY WARRANTY; without even the implied warranty of
rem  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
rem  GNU Lesser General Public License for more details.
rem
rem  You should have received a copy of the GNU Lesser General Public
rem  License along with this library.  If not, see
rem  <https://www.gnu.org/licenses/>.
rem
rem  SPDX-License-Identifier: LGPL-3.0-or-later

cmake -P "%~dp0cmake\lmmp\lmmp_config.cmake" -- %*
exit /b %errorlevel%
